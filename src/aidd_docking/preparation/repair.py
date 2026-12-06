"""Reviewed receptor diagnosis/repair contracts; pure inspection, explicit execution.

Adapted policy ideas from stage0_input_triage/stage0_altloc/stage0_sanitizer
and the EGFR missing-atom script (repository MIT). No legacy runtime imports,
deletion retries, pH selection or residue conversion. The v1 route never builds
segments; explicit internal-gap v2 plans dispatch to the separate bounded model
producer and portable validators.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass
import io
import math
import re

from aidd_docking.core.authorization import require_execute_authorized
from aidd_docking.core.digests import sha256_bytes
from .contracts import PreparationError, digest, json_value
from ._keys import residue_key
from .receptor import SIDECHAINS, VARIANTS, inspect_receptor
from .connectivity import receptor_connectivity, require_pairs, disulfide_pairs
from .occupancy import checked_profile, UNOBSERVED_PROFILE


def refuse(code, message):
    raise PreparationError(code, message, stage='receptor_repair')


def _within(value, lower, upper):
    # Floating arithmetic only, far below the 0.001 A PDB precision.
    return lower-1e-9 <= value <= upper+1e-9


# Only these issue dispositions have implemented operations or reviewed retention.
# A new diagnosis code must add an explicit execution contract before it can run.
_ISSUE_DISPOSITIONS = {
    'altloc': {'repair'}, 'missing_atoms': {'repair'},
    'missing_record_discrepancy': {'accept_unrepaired'},
    'occupancy': {'accept_unrepaired'}, 'fragment_break': {'accept_unrepaired'},
    'numbering_only_gap': {'accept_unrepaired'}, 'termini': {'accept_unrepaired'},
    'ionization': {'accept_unrepaired'},
    'nonstandard_chemistry': set(), 'chemical_records': set(),
    'extra_atoms': set(), 'connection_unknown': set(),
}


@dataclass(frozen=True)
class RepairPolicy:
    schema_id: str = 'aidd-receptor-repair-policy-v1'
    near_cutoff_angstrom: float = 5.0
    peptide_CN_min_angstrom: float = 1.1
    peptide_CN_max_angstrom: float = 1.7
    occupancy_tie_tolerance: float = 0.01
    retained_atom_max_axis_delta_angstrom: float = 0.001
    new_atom_min_separation_angstrom: float = 0.5
    added_bond_min_angstrom: float = 0.8
    added_bond_max_angstrom: float = 2.2
    pdbfixer_seed: int = 20261025
    meeko_supported_version: str = '0.8.0'

    def __post_init__(self):
        expected = ('aidd-receptor-repair-policy-v1',5.0,1.1,1.7,0.01,0.001,0.5,0.8,2.2,20261025,'0.8.0')
        values = tuple(asdict(self).values())
        if values != expected or any(type(a) is not type(b) for a,b in zip(values,expected)):
            refuse('REPAIR_POLICY', 'Only the frozen provisional v1 policy is supported')


@dataclass(frozen=True)
class SiteContext:
    source_sha256: str
    frame_id: str
    ligand_heavy_coordinates: tuple = ()
    box_center: tuple | None = None
    box_size: tuple | None = None
    schema_id: str = 'aidd-receptor-site-v1'

    def __post_init__(self):
        if (self.schema_id != 'aidd-receptor-site-v1' or not isinstance(self.source_sha256,str) or
            not re.fullmatch('[0-9a-f]{64}',self.source_sha256) or not isinstance(self.frame_id,str) or not self.frame_id.strip()):
            refuse('SITE_CONTEXT', 'Supply version, coordinate-frame identifier and source SHA256')
        coords = tuple(tuple(x) for x in self.ligand_heavy_coordinates)
        center = tuple(self.box_center) if self.box_center is not None else None
        size = tuple(self.box_size) if self.box_size is not None else None
        for xyz in (*coords, *((center,) if center is not None else ()), *((size,) if size is not None else ())):
            if len(xyz)!=3 or any(type(v) not in (int,float) or not math.isfinite(v) for v in xyz):
                refuse('SITE_CONTEXT', 'Coordinates must be finite numeric triples')
        if (center is None)!=(size is None) or (size is not None and any(v<=0 for v in size)):
            refuse('SITE_CONTEXT', 'Box center and positive sizes must be supplied together')
        object.__setattr__(self,'ligand_heavy_coordinates',coords)
        object.__setattr__(self,'box_center',center)
        object.__setattr__(self,'box_size',size)

    def to_dict(self):
        return {'schema_id':self.schema_id,'source_sha256':self.source_sha256,'frame_id':self.frame_id,
                'ligand_heavy_coordinates':[list(x) for x in self.ligand_heavy_coordinates],
                'box_center':list(self.box_center) if self.box_center is not None else None,
                'box_size':list(self.box_size) if self.box_size is not None else None}


def _site(payload):
    if payload is None:
        return None
    if type(payload) is not dict or set(payload)!=set(SiteContext.__dataclass_fields__):
        refuse('SITE_CONTEXT','Unexpected or missing site fields')
    try:
        return SiteContext(**payload)
    except (TypeError,ValueError) as exc:
        if isinstance(exc,PreparationError): raise
        refuse('SITE_CONTEXT',str(exc))


def _parse(data):
    """Inventory immutable PDB records; never normalize coordinates/occupancy."""
    try:
        lines=data.decode('ascii').splitlines(keepends=True)
        atoms=[]; residues={}; records=[]; explicit_breaks=[]; prior=None
        model=sum(line.startswith('MODEL ') for line in lines)
        if model>1:
            refuse('REPAIR_MODEL','Select one model before repair')
        if model:
            starts=[i for i,l in enumerate(lines) if l.startswith('MODEL ')]
            ends=[i for i,l in enumerate(lines) if l.startswith('ENDMDL')]
            if len(ends)!=1 or starts[0]>=ends[0] or any(l.startswith(('ATOM  ','HETATM')) and not starts[0]<i<ends[0] for i,l in enumerate(lines)):
                refuse('REPAIR_MODEL','Coordinates must belong to the single selected model')
        elif any(l.startswith('ENDMDL') for l in lines):
            refuse('REPAIR_MODEL','Unmatched ENDMDL')
        seen_serials=set()
        for index,line in enumerate(lines):
            if line.startswith('TER') and prior:
                explicit_breaks.append(prior)
            if line.startswith(('REMARK 465','REMARK 470','SEQRES','LINK  ','CONECT','SSBOND','MODRES')):
                records.append(line.rstrip())
            if not line.startswith(('ATOM  ','HETATM')):
                continue
            if len(line.rstrip('\n'))<78:
                refuse('REPAIR_PDB','Complete PDB element/coordinate columns are required')
            chain=line[21]; number=line[22:26].strip(); insertion=line[26].strip()
            if not re.fullmatch('[A-Za-z0-9]',chain) or not re.fullmatch(r'-?\d+',number) or (insertion and not re.fullmatch('[A-Za-z]',insertion)):
                refuse('REPAIR_PDB','Unsupported residue identifier')
            resid=residue_key(chain,number,insertion); name=line[12:16].strip(); resname=line[17:20].strip()
            xyz=tuple(float(line[a:b]) for a,b in ((30,38),(38,46),(46,54)))
            occupancy=float(line[54:60]); serial=int(line[6:11]); element=line[76:78].strip().capitalize()
            if serial in seen_serials or not all(math.isfinite(v) for v in (*xyz,occupancy)):
                refuse('REPAIR_PDB','Duplicate serial or nonfinite PDB value')
            if resname in SIDECHAINS and line.startswith('ATOM') and element!='H' and (element not in ('C','N','O','S') or not name.startswith(element)):
                refuse('REPAIR_CHEMISTRY','Standard-protein atom name/element mismatch')
            seen_serials.add(serial)
            if resid in residues and residues[resid]['name']!=resname:
                refuse('REPAIR_MICROHETEROGENEITY','Residue-name alternatives require specialist review')
            residues.setdefault(resid,{'name':resname,'chain':chain,'number':int(number),'insertion':insertion,'atoms':[]})
            atom={'resid':resid,'name':name,'resname':resname,'element':element,'xyz':xyz,'occupancy':occupancy,
                  'altloc':line[16].strip(),'line':index,'serial':serial,'record':line[:6].strip()}
            residues[resid]['atoms'].append(atom); atoms.append(atom); prior=resid
        if not atoms:
            refuse('REPAIR_PDB','No atoms')
        return lines,residues,atoms,records,explicit_breaks
    except PreparationError:
        raise
    except (ValueError,TypeError,UnicodeError) as exc:
        refuse('REPAIR_PDB',str(exc))


def _distances(atoms,site,policy):
    coords=[a['xyz'] for a in atoms if a['element']!='H']
    ligand=None; boundary=None
    if coords and site is not None and site.ligand_heavy_coordinates:
        ligand=min(math.dist(x,y) for x in coords for y in site.ligand_heavy_coordinates)
    if coords and site is not None and site.box_center is not None:
        def signed(x):
            delta=[abs(a-b)-c/2 for a,b,c in zip(x,site.box_center,site.box_size)]
            return math.sqrt(sum(max(v,0)**2 for v in delta)) if max(delta)>0 else max(delta)
        boundary=min(signed(x) for x in coords)
    distance=min((x for x in (ligand,boundary) if x is not None),default=None)
    return {'observed_ligand_min_angstrom':ligand,'observed_box_signed_boundary_angstrom':boundary,
            'box_convention':'negative inside; zero surface; positive Euclidean outside',
            'triage':'unknown' if distance is None else 'near' if distance<=policy.near_cutoff_angstrom else 'far',
            'missing_geometry_distance_angstrom':None}


def _candidates(residue):
    labels=sorted({a['altloc'] for a in residue['atoms'] if a['altloc']}) or ['']
    output={}
    for label in labels:
        selected=[a for a in residue['atoms'] if a['altloc'] in ('',label)]
        if len({a['name'] for a in selected})!=len(selected):
            refuse('REPAIR_DUPLICATE','Duplicate shared/candidate atom name')
        output[label]=selected
    return output


def _peptide_connection(first, second, choices, policy):
    """All eligible coherent endpoints must agree; never any-good-pair rescue."""
    candidates = []
    missing = False
    for residue, name in ((first, 'C'), (second, 'N')):
        options = _candidates(residue)
        label = choices.get(residue['atoms'][0]['resid'])
        if label is not None:
            options = {label: options[label]}
        endpoints = {}
        for atoms in options.values():
            found = [a for a in atoms if a['name'] == name]
            if len(found) != 1:
                missing = True
            else:
                endpoints[found[0]['serial']] = found[0]
        candidates.append(tuple(endpoints.values()))
    pairs = []
    for left in candidates[0]:
        for right in candidates[1]:
            if left['altloc'] and right['altloc'] and left['altloc'] != right['altloc']:
                continue
            distance = math.dist(left['xyz'], right['xyz'])
            pairs.append({'C_serial':left['serial'], 'N_serial':right['serial'],
                          'C_altloc':left['altloc'], 'N_altloc':right['altloc'],
                          'distance_angstrom':distance})
    good = [_within(p['distance_angstrom'], policy.peptide_CN_min_angstrom,
                    policy.peptide_CN_max_angstrom) for p in pairs]
    if missing or not pairs or (any(good) and not all(good)):
        status = 'unknown'
    else:
        status = 'continuous' if all(good) else 'broken'
    return status, pairs, missing


def diagnose_receptor(data: bytes, *, site: SiteContext | None = None, policy: RepairPolicy | None = None,
                      altloc_choices: dict | None = None):
    """Pure inventory; optional declared altlocs constrain continuity only.

    Without choices all coherent endpoint pairs must agree. Inventory/occupancy
    findings still describe raw records; no state or missing geometry is inferred.
    """
    policy=policy or RepairPolicy()
    if type(policy) is not RepairPolicy or (site is not None and type(site) is not SiteContext):
        refuse('REPAIR_POLICY','Use versioned policy/site contracts')
    lines,residues,atoms,records,breaks=_parse(data)
    choices = {} if altloc_choices is None else altloc_choices
    if type(choices) is not dict:
        refuse('REPAIR_ALTLOC','Altloc choices must map exact residue IDs to observed labels')
    for resid,label in choices.items():
        if (resid not in residues or type(label) is not str or not label or
            label not in _candidates(residues[resid]) or
            not any(a['altloc'] for a in residues[resid]['atoms'])):
            refuse('REPAIR_ALTLOC','Unknown residue or unobserved altloc choice: '+str(resid))
    issues=[]
    def add(code,ids,evidence,suggestion='review'):
        selected=[a for r in ids for a in residues[r]['atoms']]
        body={'code':code,'residues':ids,'evidence':evidence,'distance':_distances(selected,site,policy),'suggestion':suggestion}
        body['issue_id']='issue-'+digest(body)[:20];issues.append(body)
    chains={c:[r for r,v in residues.items() if v['chain']==c] for c in dict.fromkeys(v['chain'] for v in residues.values())}
    for resid,residue in residues.items():
        candidates=_candidates(residue)
        nonstandard=residue['name'] not in SIDECHAINS or any(a['record']!='ATOM' for a in residue['atoms'])
        if nonstandard:
            add('nonstandard_chemistry',[resid],{'name':residue['name'],'records':sorted({a['record'] for a in residue['atoms']})})
            continue
        expected={'N','CA','C','O',*SIDECHAINS[residue['name']].split()}
        if resid==chains[residue['chain']][-1] or resid in breaks: expected.add('OXT')
        scores={label:{'heavy_count':len({a['name'] for a in aa if a['element']!='H'} & expected),
                       'occupancy':sum(a['occupancy'] for a in aa)/len(aa)} for label,aa in candidates.items()}
        missing={label:sorted(expected-{a['name'] for a in aa if a['element']!='H'}) for label,aa in candidates.items()}
        if len(candidates)>1 or next(iter(candidates))!='':
            best_count=max(s['heavy_count'] for s in scores.values())
            winners=[label for label,s in scores.items() if s['heavy_count']==best_count]
            best_occ=max(scores[label]['occupancy'] for label in winners)
            winners=[label for label in winners if best_occ-scores[label]['occupancy']<=policy.occupancy_tie_tolerance]
            triage=_distances(residue['atoms'],site,policy)['triage']
            preferred=winners[0] if len(winners)==1 else 'A' if triage=='far' and 'A' in winners else None
            add('altloc',[resid],{'candidates':scores,'preferred':preferred,'tie':len(winners)>1},'repair' if preferred else 'review')
        union_missing=set().union(*(set(v) for v in missing.values()))
        if union_missing:
            add('missing_atoms',[resid],{'by_altloc':missing,'missing_geometry':'unknown','records':[r for r in records if r.startswith('REMARK 470')]},
                'repair' if _distances(residue['atoms'],site,policy)['triage']=='far' else 'review')
        fractional=[a['serial'] for a in residue['atoms'] if a['occupancy']!=1]
        if fractional:
            add('occupancy',[resid],{'serials':fractional,'values':[a['occupancy'] for a in residue['atoms'] if a['occupancy']!=1]})
        extra=set(a['name'] for a in residue['atoms'] if a['element']!='H')-expected
        if extra and extra!={'OXT'}:
            add('extra_atoms',[resid],{'atoms':sorted(extra)})
    for record in records:
        if record.startswith('REMARK 470'):
            match=re.match(r'^REMARK 470\s+([A-Z]{3})\s+([A-Za-z0-9])\s+(-?\d+)([A-Za-z]?)\s+(.+)$',record)
            if match:
                resid=f'{match[2]}:{match[3]}{match[4]}'
                if resid in residues:
                    names=match[5].split();present={a['name'] for a in residues[resid]['atoms']}
                    if set(names)&present:
                        add('missing_record_discrepancy',[resid],{'record':record,'recorded_missing_now_observed':sorted(set(names)&present)})
    # PDB missing-record columns, plus raw records, retain uncertainty independently.
    missing_residues=[]
    for record in records:
        if record.startswith('REMARK 465'):
            match=re.match(r'^REMARK 465\s+([A-Z]{3})\s+([A-Za-z0-9])\s+(-?\d+)([A-Za-z]?)\s*$',record)
            if match:missing_residues.append({'name':match[1],'chain':match[2],'number':int(match[3]),'insertion':match[4]})
    for chain,ids in chains.items():
        for first,second in zip(ids,ids[1:]):
            a,b=residues[first],residues[second]
            connection,pairs,missing_endpoint=_peptide_connection(a,b,choices,policy)
            distances=[p['distance_angstrom'] for p in pairs]
            geometric=connection=='continuous'
            number_gap=b['number']-a['number'] not in (0,1)
            missing=[r for r in missing_residues if r['chain']==chain and a['number']<r['number']<b['number']]
            ter=first in breaks
            if number_gap or not geometric or missing or ter:
                code='connection_unknown' if connection=='unknown' else 'numbering_only_gap' if number_gap and geometric and not missing and not ter else 'fragment_break'
                evidence={'CN_distances_angstrom':distances,'numbering_gap':number_gap,'missing_records':missing,
                    'explicit_TER':ter,'missing_segment_coordinates':'unknown','sequence_evidence':[r for r in records if r.startswith('SEQRES')],
                    'sequence_mapping':'not established; geometry alone does not establish sequence identity'}
                if connection=='unknown' or any(p['C_altloc'] or p['N_altloc'] for p in pairs):
                    evidence['continuity']={'basis':'selected or all compatible backbone altlocs with shared blank records',
                        'status':connection,'pairs':pairs,'missing_endpoint_candidate':missing_endpoint,
                        'selected_altlocs':{r:choices[r] for r in (first,second) if r in choices}}
                add(code,[first,second],evidence,'accept_unrepaired' if code=='numbering_only_gap' else 'review')
        add('termini',[ids[0],ids[-1]],{'chain':chain,'requires':'explicit charged endpoints; no inferred pH','missing_terminal_records':[r for r in missing_residues if r['chain']==chain and (r['number']<residues[ids[0]]['number'] or r['number']>residues[ids[-1]]['number'])]})
    connectivity = receptor_connectivity(lines, chains)
    if connectivity['stops']:
        add('chemical_records', list(residues), {'records': records, 'findings': connectivity['stops']})
    for resid,residue in residues.items():
        if residue['name'] in ('HIS','CYS','ASP','GLU','LYS'):
            add('ionization',[resid],{'residue_name':residue['name'],'requires':'explicit reviewed template; not selected by diagnosis'})
    result={'schema_id':'aidd-receptor-diagnosis-v1','source_sha256':sha256_bytes(data),
            'site':site.to_dict() if site is not None else None,'policy':asdict(policy),'issues':issues,
            'residue_order':list(residues),'chains':chains,'records':records}
    if disulfide_pairs(connectivity):
        result['connectivity'] = connectivity
    result['self_digest']=digest(result)
    return result


def _decision_altlocs(diagnosis, decisions):
    if type(decisions) is not dict:
        refuse('REPAIR_DECISION','Decisions must map source issue IDs to explicit choices')
    choices={}
    for issue in diagnosis['issues']:
        if issue['code']=='altloc':
            decision=decisions.get(issue['issue_id'])
            label=decision.get('altloc') if type(decision) is dict else None
            if type(label) is not str or label not in issue['evidence']['candidates']:
                refuse('REPAIR_ALTLOC','Choose one observed residue altloc explicitly')
            choices[issue['residues'][0]]=label
    return choices


def create_repair_plan(data, *, site, decisions, target_state, reviewed_by, review_reason, segments=None, occupancy_profile=None):
    """Bind human-reviewed choices; this function never executes a repair."""
    diagnosis=diagnose_receptor(data,site=site)
    diagnosis=diagnose_receptor(data,site=site,altloc_choices=_decision_altlocs(diagnosis,decisions))
    plan={'schema_id':'aidd-receptor-repair-plan-v1','source_sha256':sha256_bytes(data),
          'site':diagnosis['site'],'site_digest':digest({'site':diagnosis['site']}),
          'policy':diagnosis['policy'],'diagnosis_digest':diagnosis['self_digest'],
          'decisions':decisions,'target_state':target_state,'segments':segments or list(diagnosis['chains'].values()),
          'reviewed_by':reviewed_by,'review_reason':review_reason,'meeko_version':'0.8.0'}
    if checked_profile(occupancy_profile) is not None:plan['occupancy_profile']=occupancy_profile
    plan=json_value(plan);plan['self_digest']=digest(plan)
    validate_repair_plan(data,plan)
    return plan


def _selected(data,plan):
    lines,residues,atoms,records,breaks=_parse(data)
    labels={}
    diagnosis=diagnose_receptor(data,site=_site(plan['site']))
    for issue in diagnosis['issues']:
        if issue['code']=='altloc':labels[issue['residues'][0]]=plan['decisions'][issue['issue_id']]['altloc']
    chosen=[];deleted=[];selected_atoms=[]
    for atom in atoms:
        if atom['altloc'] and atom['altloc']!=labels.get(atom['resid']):deleted.append(atom)
        else:selected_atoms.append(atom)
    by_line={a['line']:a for a in selected_atoms}
    # Preserve original atom coordinates/serials/occupancies; only clear altlocs.
    segment_ends={s[-1] for s in plan['segments']}
    previous=None
    for index,line in enumerate(lines):
        if line.startswith(('ANISOU','SIGATM','SIGUIJ')):
            # These coupled records are unsupported rather than silently deleted.
            refuse('REPAIR_COUPLED_RECORD','Resolve coupled uncertainty records explicitly')
        if line.startswith(('ATOM  ','HETATM')):
            if index not in by_line:continue
            atom=by_line[index]
            if previous and previous!=atom['resid'] and previous in segment_ends:chosen.append('TER\n')
            chosen.append(line[:16]+' '+line[17:]);previous=atom['resid']
        elif not line.startswith('TER'):
            chosen.append(line)
    return ''.join(chosen).encode('ascii'),selected_atoms,deleted


def validate_repair_plan(data,plan,*,state=None):
    if type(plan) is dict and plan.get('schema_id')=='aidd-receptor-model-plan-v2':
        from .modeling import validate_model_plan
        return validate_model_plan(data,plan,state=state)
    required={'schema_id','source_sha256','site','site_digest','policy','diagnosis_digest','decisions','target_state','segments','reviewed_by','review_reason','meeko_version','self_digest'}
    if type(plan) is not dict or not required<=set(plan)<=required|{'occupancy_profile'} or plan['schema_id']!='aidd-receptor-repair-plan-v1':
        refuse('REPAIR_PLAN','Unexpected plan shape/version')
    profile=checked_profile(plan.get('occupancy_profile'))
    if 'occupancy_profile' in plan and profile is None:refuse('REPAIR_OCCUPANCY_PROFILE','Omit absent profile; do not encode a null choice')
    if digest({k:v for k,v in plan.items() if k!='self_digest'})!=plan['self_digest'] or plan['source_sha256']!=sha256_bytes(data):
        refuse('REPAIR_PLAN_DIGEST','Plan/input changed')
    if any(type(plan[k]) is not str or not plan[k].strip() for k in ('reviewed_by','review_reason')):
        refuse('REPAIR_REVIEW','Reviewer and explicit rationale are required')
    try: policy=RepairPolicy(**plan['policy'])
    except (TypeError,KeyError):refuse('REPAIR_POLICY','Invalid policy')
    if plan['meeko_version']!='0.8.0':refuse('DEPENDENCY_VERSION','Reviewed treatment supports Meeko 0.8.0 only')
    site=_site(plan['site'])
    diagnosis=diagnose_receptor(data,site=site,policy=policy)
    diagnosis=diagnose_receptor(data,site=site,policy=policy,altloc_choices=_decision_altlocs(diagnosis,plan['decisions']))
    if plan['site_digest']!=digest({'site':diagnosis['site']}) or diagnosis['self_digest']!=plan['diagnosis_digest']:
        refuse('REPAIR_PLAN_DIGEST','Site/policy/diagnosis changed')
    if type(plan['decisions']) is not dict or set(plan['decisions'])!={i['issue_id'] for i in diagnosis['issues']}:
        refuse('REPAIR_COVERAGE','Every issue needs exactly one disposition')
    _,residues,atoms,_,breaks=_parse(data)
    segments=plan['segments']
    if (type(segments) is not list or not segments or any(type(s) is not list or len(s)<2 for s in segments) or
        [r for s in segments for r in s]!=list(residues) or any(len({residues[r]['chain'] for r in s})!=1 for s in segments)):
        refuse('REPAIR_SEGMENTS','Explicit ordered segments must exactly cover residues; single-residue fragments unsupported')
    boundaries={(a[-1],b[0]) for a,b in zip(segments,segments[1:])}
    for issue in diagnosis['issues']:
        decision=plan['decisions'][issue['issue_id']]
        if type(decision) is not dict or set(decision)-{'disposition','reason','altloc','treatment'} or not {'disposition','reason'}.issubset(decision):
            refuse('REPAIR_DECISION','Invalid decision fields')
        disposition=decision['disposition'];code=issue['code']
        if disposition not in ('repair','accept_unrepaired','block') or type(decision['reason']) is not str or not decision['reason'].strip():
            refuse('REPAIR_DECISION','Disposition and explicit rationale required')
        if disposition=='block':refuse('REPAIR_REVIEW','Plan retains a blocked issue')
        if code in ('nonstandard_chemistry','chemical_records','extra_atoms','connection_unknown'):
            if code == 'chemical_records':
                first = issue['evidence']['findings'][0]
                refuse('REPAIR_UNSUPPORTED', first['reason'] + ' ' + first['next_action'])
            refuse('REPAIR_UNSUPPORTED',f'{code} needs specialist treatment')
        if disposition not in _ISSUE_DISPOSITIONS.get(code, set()):
            refuse('REPAIR_DISPOSITION',f'{code} does not support {disposition}')
        if code=='altloc':
            if disposition!='repair' or decision.get('altloc') not in issue['evidence']['candidates']:
                refuse('REPAIR_ALTLOC','Choose one complete residue candidate explicitly')
        elif code=='missing_atoms':
            if disposition!='repair':refuse('REPAIR_INCOMPLETE','Missing atoms cannot be called repaired by warning')
            alt_issue=next((i for i in diagnosis['issues'] if i['code']=='altloc' and i['residues']==issue['residues']),None)
            label=plan['decisions'][alt_issue['issue_id']]['altloc'] if alt_issue else ''
            if set(issue['evidence']['by_altloc'][label])&{'N','CA','C','O'}:
                refuse('REPAIR_BACKBONE','Missing backbone requires separate modeling review')
        elif code=='occupancy':
            values=issue['evidence']['values']
            has_zero=any(v==0 for v in values)
            zero_selected=(profile==UNOBSERVED_PROFILE and decision.get('treatment')==UNOBSERVED_PROFILE)
            if disposition!='accept_unrepaired' or any(v<0 or v>1 for v in values) or (has_zero and not zero_selected):
                refuse('REPAIR_OCCUPANCY','Retain reviewed positive fractional occupancies; zero requires explicit unobserved-model profile/treatment, never occupancy1')
            if not has_zero and decision.get('treatment')==UNOBSERVED_PROFILE:
                refuse('REPAIR_OCCUPANCY','Unobserved zero-occupancy treatment must bind actual zero records')
        elif code=='fragment_break':
            if any(v<policy.peptide_CN_min_angstrom for v in issue['evidence']['CN_distances_angstrom']):
                refuse('REPAIR_CONNECTION','Overlapping endpoints cannot become accepted fragment ends')
            if (tuple(issue['residues']) not in boundaries or decision.get('treatment')!='charged_fragment_ends' or disposition!='accept_unrepaired'):
                refuse('REPAIR_GAP','Only explicit charged fragment ends are supported; no loop modeling/caps')
        elif code=='numbering_only_gap':
            if disposition!='accept_unrepaired' or tuple(issue['residues']) in boundaries:
                refuse('REPAIR_GAP','Connected numbering gaps retain original identifiers/connectivity')
        elif code in ('termini','ionization') and disposition!='accept_unrepaired':
            refuse('REPAIR_STATE','State confirmation is not a repair or pH prediction')
    # Forbid invented fragment cuts at otherwise continuous connections.
    justified={tuple(i['residues']) for i in diagnosis['issues'] if i['code']=='fragment_break'}
    for first,second in boundaries:
        if residues[first]['chain']==residues[second]['chain'] and (first,second) not in justified:
            refuse('REPAIR_SEGMENTS','No invented fragment cut')
    selected,chosen,_=_selected(data,plan)
    target=plan['target_state']
    if type(target) is not dict or set(target)!= {'chains','templates','termini','disulfides','ionization_confirmed'}:
        refuse('REPAIR_STATE','Supply complete target state without a not-yet-known output digest')
    if target['ionization_confirmed'] is not True or target['chains']!=list(diagnosis['chains']) or target['termini']!={c:{'n':'charged','c':'charged'} for c in diagnosis['chains']}:
        refuse('REPAIR_STATE','Exact chains and explicitly charged endpoint states required')
    if state is not None and ({k:v for k,v in state.items() if k!='source_sha256'}!=target or state.get('source_sha256')!=sha256_bytes(data)):
        refuse('REPAIR_STATE','Request and approved target state disagree')
    if type(target['templates']) is not dict or set(target['templates'])!=set(residues):
        refuse('REPAIR_STATE','Templates must cover every original residue')
    for segment in segments:
        for idx,resid in enumerate(segment):
            prefix='N' if idx==0 else 'C' if idx==len(segment)-1 else ''
            name=residues[resid]['name']
            if target['templates'][resid] not in {prefix+x for x in VARIANTS.get(name,{name})}:
                refuse('REPAIR_STATE','Unsupported or unresolved residue/fragment terminal template')
        for first,second in zip(segment,segment[1:]):
            a=next((v for v in chosen if v['resid']==first and v['name']=='C'),None)
            b=next((v for v in chosen if v['resid']==second and v['name']=='N'),None)
            if a is None or b is None or not _within(math.dist(a['xyz'],b['xyz']),policy.peptide_CN_min_angstrom,policy.peptide_CN_max_angstrom):
                refuse('REPAIR_CONNECTION','Selected segment is not geometrically peptide-continuous')
    if type(target['disulfides']) is not list:
        refuse('REPAIR_STATE','Disulfides need an explicit list')
    paired=set();sg={a['resid']:a['xyz'] for a in chosen if a['name']=='SG'}
    for pair in target['disulfides']:
        if (type(pair) is not list or len(pair)!=2 or any(type(r) is not str or r not in sg or r in paired for r in pair)
            or pair[0]==pair[1] or any(not target['templates'][r].endswith('CYX') for r in pair)
            or not 1.5<=math.dist(sg[pair[0]],sg[pair[1]])<=2.5):
            refuse('REPAIR_STATE','Disulfide state/observed SG geometry is unresolved')
        paired.update(pair)
    if paired!={r for r,t in target['templates'].items() if t.endswith('CYX')}:
        refuse('REPAIR_STATE','Every CYX must belong to an explicit observed disulfide')
    if 'connectivity' in diagnosis:
        require_pairs(diagnosis['connectivity'], target['disulfides'], stage='receptor_repair')
    pairs={frozenset(x) for x in target['disulfides']}
    if any(math.dist(x,y)<=2.5 and frozenset((a,b)) not in pairs for i,(a,x) in enumerate(sg.items()) for b,y in list(sg.items())[i+1:]):
        refuse('REPAIR_STATE','Close SG atoms require explicit state review')
    planned_additions(selected,plan)
    return diagnosis


def planned_additions(selected,plan):
    _,residues,_,_,_=_parse(selected)
    result=[]
    for segment in plan['segments']:
        for resid in segment:
            residue=residues[resid]
            expected={'N','CA','C','O',*SIDECHAINS[residue['name']].split()}
            if resid==segment[-1]:expected.add('OXT')
            present={a['name'] for a in residue['atoms'] if a['element']!='H'}
            if present-expected:refuse('REPAIR_EXTRA_ATOMS','Unexpected atom cannot be removed by repair')
            result.extend([resid,name] for name in sorted(expected-present))
    return result


# Parent edges for placement sanity, not a force field or complete bond validator.
_PARENTS = {'CB':'CA','OXT':'C','CG':'CB','CG1':'CB','CG2':'CB','OG':'CB','OG1':'CB','SG':'CB',
    'CD':'CG','CD1':'CG','CD2':'CG','ND1':'CG','ND2':'CG','OD1':'CG','OD2':'CG','SD':'CG',
    'CE':'CD','CE1':'CD1','CE2':'CD2','NE':'CD','NE1':'CD1','NE2':'CD','OE1':'CD','OE2':'CD',
    'NZ':'CE','CZ':'CE','CZ2':'CE2','CZ3':'CE3','CH2':'CZ2','NH1':'CZ','NH2':'CZ','OH':'CZ','CE3':'CD2'}


_PDBFIXER_IDENTITY = 'pdbfixer-standard-heavy-atoms-v1'
_PDBFIXER_GEOMETRY_IDENTITY = 'pdbfixer-standard-heavy-atoms-v2'


def _pdbfixer_settings(version, openmm_version):
    # Support is limited to the inspected PDBFixer/OpenMM pair. The step-call
    # bound comes from stock PDBFixer 1.12.0, not an OpenMM compatibility claim.
    if version != '1.12.0':
        refuse('DEPENDENCY_VERSION','Native repair supports inspected PDBFixer 1.12.0 only')
    if type(openmm_version) is not str or openmm_version != '8.6.1':
        refuse('DEPENDENCY_VERSION','Native repair supports inspected PDBFixer 1.12.0 + OpenMM 8.6.1 only')
    return {
        'adapter':_PDBFIXER_IDENTITY,'version':version,'openmm_version':openmm_version,
        'seed':RepairPolicy().pdbfixer_seed,'platform':'CPU','missingResidues':'cleared',
        'operations':['findMissingResidues','clear_missingResidues','findMissingAtoms','addMissingAtoms','write_keepIds'],
        'global_relaxation':False,
        'new_atom_placement':'Stock PDBFixer new-atom minimization; may include conditional local Langevin dynamics',
        'internal_dynamics':{
            'possible':True,'scope':'new atoms; existing atoms massless',
            'algorithm':'LangevinIntegrator','temperature_kelvin':300,
            'friction_per_picosecond':10,'timestep_femtoseconds':5,
            'trigger':'post-minimization nearest eligible new-atom pair below 0.13 nm; multiple residues only',
            'pair_exclusions':['same residue','directly bonded'],
            'max_rounds':10,'steps_per_round':200,'max_steps':2000,
            'bounds_basis':'stock PDBFixer 1.12.0 addMissingAtoms source inspection',
            'observed_activation':None,'observed_steps':None,
            'observation':'not exposed by stock API; no step instrumentation'},
        'hydrogen_addition':False,'heterogen_deletion':False,'residue_conversion':False}


def _oxt_roles(plan,diagnosis,additions):
    chain_ends={ids[-1] for ids in diagnosis['chains'].values()}
    return [{'residue':r,'role':'chain_terminus' if r in chain_ends else 'charged_fragment_end'}
            for r,n in sorted(additions) if n=='OXT']


def _geometry_settings(version,openmm_version,*,additions,roles,recovery,stock_sha256,initial):
    from ._repair_geometry import METHOD, BOUNDS
    settings=_pdbfixer_settings(version,openmm_version)
    invoked=any(n!='OXT' for r,n in additions)
    settings.update(adapter=_PDBFIXER_GEOMETRY_IDENTITY,
        operations=['findMissingResidues','clear_missingResidues','findMissingAtoms','check_exact_plan',
                    'clear_missingTerminals']+(['addMissingAtoms'] if invoked else [])+
                   ['write_keepIds','planned_oxt','conditional_local_recovery','validate_added_geometry'],
        new_atom_placement='Stock sidechain first; deterministic planned OXT; conditional observed-anchor template recovery',
        pdbfixer_constructed=True,pdbfixer_invoked=invoked,
        pdbfixer_invocation_scope='addMissingAtoms placement only; inventory constructor always used',
        oxt_placement='deterministic_planar_bisector_v1',oxt_roles=roles,
        local_template_recovery='conditional_anchor_frame_12chi_v1',
        recovered_residues=[r['residue'] for r in recovery],recovery_records=recovery,
        stock_output_sha256=stock_sha256,initial_geometry_violations=initial,
        initial_geometry_stage='stock sidechains plus deterministic OXT; before conditional recovery',
        geometry_policy={'method':METHOD,'bounds':json_value(BOUNDS)})
    if not invoked:
        settings['internal_dynamics']=dict(settings['internal_dynamics'],possible=False,
            observed_activation=False,observed_steps=0,
            observation='addMissingAtoms not invoked; no stock placement/minimization/dynamics')
    return settings


def _checked_recovery(records,additions,observed):
    from ._repair_geometry import BOUNDS
    if type(records) is not list:refuse('REPAIR_TOOL_SETTINGS','Missing bounded local recovery observations')
    seen=set()
    for record in records:
        required={'residue','anchors','added_atoms','template_coordinates_sha256','selected_index','candidates'}
        if type(record) is not dict or set(record)!=required:refuse('REPAIR_TOOL_SETTINGS','Malformed recovery record')
        r=record['residue']
        if type(r) is not str:refuse('REPAIR_TOOL_SETTINGS','Recovery residue must be an exact source ID')
        names=sorted(n for resid,n in additions if resid==r and n!='OXT')
        if not names or r in seen or record['added_atoms']!=names:
            refuse('REPAIR_TOOL_SETTINGS','Recovery must bind exactly planned sidechain additions')
        seen.add(r)
        anchors=record['anchors']
        if (type(anchors) is not list or len(anchors)!=3 or
            any(type(n) is not str or not n or n in names for n in anchors) or len(set(anchors))!=3 or
            type(record['template_coordinates_sha256']) is not str or
            not re.fullmatch('[0-9a-f]{64}',record['template_coordinates_sha256'])):
            refuse('REPAIR_TOOL_SETTINGS','Missing observed anchor/template binding')
        from ._model_topology import TOPOLOGY
        source={a['name']:a for a in observed if a['resid']==r}
        if any(n not in source for n in anchors):refuse('REPAIR_TOOL_SETTINGS','Recovery anchors are not observed source atoms')
        bonds={frozenset(edge) for edge in TOPOLOGY['residues'][source[anchors[0]]['resname']]['bonds']}
        attachments={o for edge in bonds if edge&set(names) for o in edge-set(names)}
        if (attachments!={anchors[2]} or
            frozenset(anchors[:2]) not in bonds or frozenset(anchors[1:]) not in bonds):
            refuse('REPAIR_TOOL_SETTINGS','Recovery frame differs from source topology/attachment')
        rows=record['candidates'];index=record['selected_index']
        if type(rows) is not list or len(rows)!=12 or type(index) is not int or not 0<=index<12:
            refuse('REPAIR_TOOL_SETTINGS','Recovery is one fixed12-angle scan')
        accepted=[]
        for i,row in enumerate(rows):
            if (type(row) is not dict or set(row)!={'index','accepted','minimum_clearance_angstrom','violations'} or
                type(row['index']) is not int or row['index']!=i or type(row['accepted']) is not bool or
                type(row['violations']) is not list or len(row['violations'])>128):
                refuse('REPAIR_TOOL_SETTINGS','Invalid recovery candidate observation')
            clearance=row['minimum_clearance_angstrom']
            if row['accepted']:
                if (row['violations'] or type(clearance) not in (int,float) or not math.isfinite(clearance) or clearance<1.5):
                    refuse('REPAIR_TOOL_SETTINGS','Accepted recovery candidate lacks valid geometry/clearance')
                accepted.append(i)
            elif not row['violations'] or clearance is not None:
                refuse('REPAIR_TOOL_SETTINGS','Rejected recovery candidate lacks failure evidence')
        best=None
        for i in accepted:
            if best is None or rows[i]['minimum_clearance_angstrom']>rows[best]['minimum_clearance_angstrom']+BOUNDS['clearance_arithmetic_tie_angstrom']:
                best=i
        if best is None or index!=best:
            refuse('REPAIR_TOOL_SETTINGS','Recovery selection differs from frozen clearance/tie rule')
    if [r['residue'] for r in records]!=sorted(seen):refuse('REPAIR_TOOL_SETTINGS','Recovery records must have stable residue ordering')
    return records


def _checked_tool_settings(settings, additions, *, roles=None, observed=()):
    # None permits coordinate-only validation. Published handoffs must provide
    # execution metadata and compare it with the manifest's adapter record.
    if settings is None:
        return {}
    settings=json_value(settings)
    expected={'adapter':'residue-altloc-selection-v1','occupancy':'retained',
              'segment_policy':'reviewed charged ends; no modeling'}
    if additions:
        if type(settings) is not dict or type(settings.get('missing_atoms')) is not dict:
            refuse('REPAIR_TOOL_SETTINGS','Missing atom-repair execution metadata')
        tool=settings['missing_atoms']
        if type(tool.get('adapter')) is not str or not tool['adapter'].strip():
            refuse('REPAIR_TOOL_SETTINGS','Missing repair adapter identity')
        if (tool['adapter'] not in (_PDBFIXER_IDENTITY,_PDBFIXER_GEOMETRY_IDENTITY) and
            {'internal_dynamics','new_atom_placement','openmm_version','detected_missing_segments','geometry_policy','recovery_records'} & set(tool)):
            refuse('REPAIR_TOOL_SETTINGS','Native PDBFixer metadata cannot be relabeled as another adapter')
        if tool['adapter']==_PDBFIXER_IDENTITY:
            native=_pdbfixer_settings(tool.get('version'),tool.get('openmm_version'))
            if type(tool.get('detected_missing_segments')) is not bool:
                refuse('REPAIR_TOOL_SETTINGS','Missing native segment detection observation')
            native['detected_missing_segments']=tool['detected_missing_segments']
            # Compare JSON values with type-sensitive hashing (False != 0).
            if digest(tool)!=digest(native):
                refuse('REPAIR_TOOL_SETTINGS','Native settings contradict inspected stock behavior or invent observations')
        elif tool['adapter']==_PDBFIXER_GEOMETRY_IDENTITY:
            recovery=_checked_recovery(tool.get('recovery_records'),additions,observed)
            stock=tool.get('stock_output_sha256');initial=tool.get('initial_geometry_violations')
            if (type(stock) is not str or not re.fullmatch('[0-9a-f]{64}',stock) or
                type(initial) is not list or len(initial)>128 or any(type(v) is not dict for v in initial)):
                refuse('REPAIR_TOOL_SETTINGS','Missing bounded stock-output/initial-geometry observations')
            native=_geometry_settings(tool.get('version'),tool.get('openmm_version'),
                additions=additions,roles=roles,recovery=recovery,stock_sha256=stock,initial=initial)
            if type(tool.get('detected_missing_segments')) is not bool:
                refuse('REPAIR_TOOL_SETTINGS','Missing native segment detection observation')
            native['detected_missing_segments']=tool['detected_missing_segments']
            if digest(tool)!=digest(native):refuse('REPAIR_TOOL_SETTINGS','Native geometry operations/provenance changed')
        expected['missing_atoms']=tool
    if digest(settings)!=digest(expected):
        refuse('REPAIR_TOOL_SETTINGS','Repair execution settings disagree with supported operations')
    return settings


def validate_repair(data,derived,plan,*,tool_settings=None):
    """Revalidate a retained derivative, without optional repair tools or writes."""
    if type(plan) is dict and plan.get('schema_id')=='aidd-receptor-model-plan-v2':
        from .modeling import validate_model_repair
        return validate_model_repair(data,derived,plan,tool_settings=tool_settings)
    diagnosis=validate_repair_plan(data,plan)
    selected,original,deleted=_selected(data,plan)
    _,_,output,_,derived_breaks=_parse(derived)
    def key(atom):return (atom['resid'],atom['name'])
    before={key(a):a for a in original};after={key(a):a for a in output}
    if len(after)!=len(output) or any(a['altloc'] for a in output):refuse('REPAIR_IDENTITY','Duplicate output atom or unresolved altloc')
    expected={tuple(x) for x in planned_additions(selected,plan)}
    settings=_checked_tool_settings(tool_settings,expected,roles=_oxt_roles(plan,diagnosis,expected),observed=original)
    if set(after)-set(before)!=expected or set(before)-set(after):
        refuse('REPAIR_ATOM_LOSS','Unexpected atom addition/loss; no deletion fallback')
    if list(dict.fromkeys(a['resid'] for a in output))!=list(dict.fromkeys(a['resid'] for a in original)):
        refuse('REPAIR_IDENTITY','Residue order/identifiers changed')
    policy=RepairPolicy();mapping=[];deltas=[]
    permitted_ends={segment[-1] for segment in plan['segments']}
    required_ends={a[-1] for a,b in zip(plan['segments'],plan['segments'][1:]) if a[-1].split(':')[0]==b[0].split(':')[0]}
    if set(derived_breaks)-permitted_ends or not required_ends.issubset(derived_breaks):
        refuse('REPAIR_CONNECTION','Derived TER records differ from reviewed fragment topology')
    for segment in plan['segments']:
        for first,second in zip(segment,segment[1:]):
            a,b=after.get((first,'C')),after.get((second,'N'))
            if a is None or b is None or not _within(math.dist(a['xyz'],b['xyz']),policy.peptide_CN_min_angstrom,policy.peptide_CN_max_angstrom):
                refuse('REPAIR_CONNECTION','Derived peptide connection changed')
    for atom_key,a in before.items():
        b=after[atom_key]
        if (a['resname'],a['element'],a['occupancy'],a['record'])!=(b['resname'],b['element'],b['occupancy'],b['record']):
            refuse('REPAIR_IDENTITY','Retained atom chemistry/occupancy changed')
        delta=max(abs(x-y) for x,y in zip(a['xyz'],b['xyz']))
        if delta>policy.retained_atom_max_axis_delta_angstrom+1e-9:refuse('REPAIR_COORDINATES','Retained atom moved beyond frozen serialization tolerance')
        mapping.append({'residue':a['resid'],'atom_name':a['name'],'source_serial':a['serial'],'derived_serial':b['serial'],'element':a['element']})
        deltas.append({'residue':a['resid'],'atom_name':a['name'],'max_axis_angstrom':delta})
    for atom_key in expected:
        atom=after[atom_key]
        if atom['element'] not in ('C','N','O','S') or not atom['name'].startswith(atom['element']) or atom['occupancy']!=1:
            refuse('REPAIR_NEW_ATOM','Unexpected new-atom chemistry/occupancy')
        parent_name=_PARENTS.get(atom['name'])
        name=atom['resname']
        if name=='ILE' and atom['name']=='CD1':parent_name='CG1'
        if name=='MET' and atom['name']=='CE':parent_name='SD'
        if name=='HIS' and atom['name']=='CE1':parent_name='ND1'
        if name in ('HIS','GLN') and atom['name']=='NE2':parent_name='CD2' if name=='HIS' else 'CD'
        if name=='ARG' and atom['name']=='CZ':parent_name='NE'
        if name in ('PHE','TYR') and atom['name']=='CZ':parent_name='CE1'
        parent=after.get((atom['resid'],parent_name))
        if parent is None or not _within(math.dist(atom['xyz'],parent['xyz']),policy.added_bond_min_angstrom,policy.added_bond_max_angstrom):
            refuse('REPAIR_NEW_GEOMETRY','New atom lacks plausible parent-bond length')
        if any(math.dist(atom['xyz'],b['xyz'])<policy.new_atom_min_separation_angstrom for k,b in after.items() if k!=atom_key):
            refuse('REPAIR_NEW_GEOMETRY','New atom has a severe overlap')
    # Exact v1 evidence replay retains its original checks/report bytes. It does
    # not gain v2 execution provenance or a retrospective geometry PASS.
    legacy=settings.get('missing_atoms',{}).get('adapter')==_PDBFIXER_IDENTITY
    if expected and not legacy:
        from ._repair_geometry import require_geometry
        require_geometry(after,expected,plan)
    state=dict(plan['target_state'],source_sha256=sha256_bytes(derived))
    record=inspect_receptor(derived,state,_reviewed_topology=plan['segments'],_accepted_occupancy=True,
                            _unobserved_occupancy_profile=plan.get('occupancy_profile'))
    report={'schema_id':'aidd-receptor-repair-report-v1','source_sha256':sha256_bytes(data),'derived_sha256':sha256_bytes(derived),
        'plan_digest':plan['self_digest'],'site_digest':plan['site_digest'],'diagnosis_digest':diagnosis['self_digest'],
        'disposition':'repaired' if expected or deleted or any(a['altloc'] for a in original) else 'accepted_unrepaired',
        'added_atoms':[{'residue':r,'atom_name':n,'element':after[(r,n)]['element']} for r,n in sorted(expected)],
        'deleted_atoms':[{'residue':a['resid'],'atom_name':a['name'],'source_serial':a['serial'],'altloc':a['altloc'],'reason':'approved_residue_altloc_selection'} for a in deleted],
        'retained_atom_map':mapping,'coordinate_deltas':deltas,'derived_state':state,
        'state_changes':{'source_state':'not inferred from PDB; original bytes retained',
                         'approved_target_state':plan['target_state'],'segments':plan['segments'],'pH_selection':False},
        'record_changes':{'source_TER_count':sum(line.startswith('TER') for line in data.decode().splitlines()),
                          'derived_TER_count':sum(line.startswith('TER') for line in derived.decode().splitlines()),
                          'altloc_markers_cleared':sum(bool(a['altloc']) for a in original),
                          'occupancy_policy':'retained without normalization'},
        'accepted_unrepaired_issues':[i for i in diagnosis['issues'] if plan['decisions'][i['issue_id']]['disposition']=='accept_unrepaired'],
        'tool_settings':settings,'warnings':['Provisional repair sanity checks are not chemical/backend acceptance.']}
    if expected and not legacy:
        from ._repair_geometry import METHOD
        report['added_geometry']={'method':METHOD,'scope':'terms involving at least one planned new heavy atom only',
            'oxt_roles':_oxt_roles(plan,diagnosis,expected),'status':'passed_provisional_checks',
            'observed_only_geometry':'not_assessed'}
    if record.unobserved_model is not None:
        report['unobserved_model']=record.unobserved_model
        if record.unobserved_model['zero_occupancy_record_count']:
            report['warnings'].append('Retained zero-occupancy coordinates are unobserved model positions, not experimentally observed/resolved geometry; PDBQT cannot encode occupancy.')
    if 'connectivity' in diagnosis:
        report['source_disulfides'] = disulfide_pairs(diagnosis['connectivity'])
    report['self_digest']=digest(report)
    return record,report


def execute_repair(data,plan,*,authorization,adapter=None,work_dir=None):
    if type(plan) is dict and plan.get('schema_id')=='aidd-receptor-model-plan-v2':
        from .modeling import execute_model_repair
        return execute_model_repair(data,plan,authorization=authorization,adapter=adapter,work_dir=work_dir)
    require_execute_authorized(authorization)
    validate_repair_plan(data,plan)
    selected,_,_=_selected(data,plan)
    additions=planned_additions(selected,plan)
    settings={'adapter':'residue-altloc-selection-v1','occupancy':'retained','segment_policy':'reviewed charged ends; no modeling'}
    derived=selected
    if additions:
        if not callable(getattr(adapter,'prepare',None)):
            refuse('REPAIR_ADAPTER_REQUIRED','Inject a missing-heavy-atom repair adapter')
        derived,tool=adapter.prepare(selected,additions=additions,authorization=authorization,plan=plan,source_data=data)
        settings['missing_atoms']=json_value(tool)
        if not isinstance(derived,bytes) or not derived:refuse('REPAIR_OUTPUT','Repair adapter returned no PDB bytes')
    record,report=validate_repair(data,derived,plan,tool_settings=settings)
    return derived,record,report


def _pdbfixer_runtime():
    """Shared inspected lazy optional runtime; callers authorize before use."""
    try:
        import importlib.metadata
        settings=_pdbfixer_settings(importlib.metadata.version('pdbfixer'),importlib.metadata.version('openmm'))
        from pdbfixer import PDBFixer
        from openmm import Platform
        from openmm.app import PDBFile
    except ImportError as exc:
        raise PreparationError('DEPENDENCY_MISSING','PDBFixer/OpenMM are optional repair dependencies; install separately after approval') from exc
    return settings,PDBFixer,Platform,PDBFile


class PDBFixerAdapter:
    """Optional native adapter. Import/construction never imports PDBFixer/OpenMM."""
    identity=_PDBFIXER_GEOMETRY_IDENTITY

    def prepare(self,data,*,additions,authorization,plan,source_data):
        require_execute_authorized(authorization)
        diagnosis=validate_repair_plan(source_data,plan)
        expected,_,_=_selected(source_data,plan)
        if data!=expected or additions!=planned_additions(expected,plan):
            refuse('REPAIR_PLAN_DIGEST','Native repair input/additions differ from bound plan')
        settings,PDBFixer,Platform,PDBFile=_pdbfixer_runtime()
        fixer=PDBFixer(pdbfile=io.StringIO(data.decode('ascii')),platform=Platform.getPlatformByName('CPU'))
        fixer.findMissingResidues()
        detected_segments=bool(fixer.missingResidues)
        fixer.missingResidues={}
        fixer.findMissingAtoms()
        # Approve precisely the missing atom names; never add all tool suggestions.
        proposed={(residue_key(r.chain.id,r.id,getattr(r,'insertionCode',None)),a.name) for r,aa in fixer.missingAtoms.items() for a in aa}
        proposed|={(residue_key(r.chain.id,r.id,getattr(r,'insertionCode',None)),name) for r,aa in fixer.missingTerminals.items() for name in aa}
        if proposed!={tuple(a) for a in additions}:refuse('REPAIR_TOOL_COVERAGE','PDBFixer suggestions differ from approved atom additions')
        sidechains={(r,n) for r,n in additions if n!='OXT'}
        if {(residue_key(r.chain.id,r.id,getattr(r,'insertionCode',None)),a.name)
            for r,aa in fixer.missingAtoms.items() for a in aa}!=sidechains:
            refuse('REPAIR_TOOL_COVERAGE','Stock sidechain inventory differs from planned nonterminal additions')
        # Do not invoke the stock inverted terminal placement or its soft forces.
        fixer.missingTerminals={}
        if sidechains:fixer.addMissingAtoms(seed=RepairPolicy().pdbfixer_seed)
        stream=io.StringIO();PDBFile.writeFile(fixer.topology,fixer.positions,stream,keepIds=True)
        # OpenMM's writer does not retain occupancy metadata. Restore source
        # occupancy only; never restore coordinates to hide a tool movement.
        raw=stream.getvalue().encode('ascii')
        _,_,original,_,_=_parse(data)
        occupancy={(a['resid'],a['name']):a['occupancy'] for a in original}
        rows,_,written,_,_=_parse(raw)
        for atom in written:
            value=occupancy.get((atom['resid'],atom['name']))
            if value is not None:
                line=rows[atom['line']]
                rows[atom['line']]=line[:54]+f'{value:6.2f}'+line[60:]
        raw=''.join(rows).encode('ascii')
        stock_sha256=sha256_bytes(raw)
        expected_keys={(a['resid'],a['name']) for a in original}|sidechains
        if {(a['resid'],a['name']) for a in written}!=expected_keys or len(written)!=len(expected_keys):
            refuse('REPAIR_ATOM_LOSS','Stock builder inventory differs from selected-plus-sidechain atoms')
        # Never restore original XYZ to conceal a stock movement.
        before={(a['resid'],a['name']):a for a in original}
        for atom in written:
            source=before.get((atom['resid'],atom['name']))
            if source is not None and (source['resname']!=atom['resname'] or source['element']!=atom['element'] or
                max(abs(a-b) for a,b in zip(source['xyz'],atom['xyz']))>RepairPolicy().retained_atom_max_axis_delta_angstrom+1e-9):
                refuse('REPAIR_COORDINATES','Stock builder changed a retained atom; no coordinate restoration')
        from ._repair_geometry import oxt_position, violations, recover, require_geometry, Work
        replacements={}
        for r,n in additions:
            if n=='OXT':replacements[(r,n)]=oxt_position({a['name']:a['xyz'] for a in original if a['resid']==r})
        raw=_write_geometry(raw,replacements,new_oxt=True)
        atoms={(a['resid'],a['name']):a for a in _parse(raw)[2]}
        all_added={tuple(a) for a in additions};work=Work();recovery=[]
        initial=violations(atoms,all_added,plan,work=work)
        failing=sorted({k[0] for item in initial for value in item['atoms']
                        if (k:=tuple(value)) in sidechains})
        for r in failing:
            name=next(a['resname'] for k,a in before.items() if k[0]==r)
            template=_template_coordinates(fixer,name)
            atoms,record=recover(atoms,all_added,plan,r,template,work=work);recovery.append(record)
        raw=_write_geometry(raw,{k:a['xyz'] for k,a in atoms.items() if k in sidechains})
        final={(a['resid'],a['name']):a for a in _parse(raw)[2]}
        require_geometry(final,all_added,plan)
        tool=_geometry_settings(settings['version'],settings['openmm_version'],additions=all_added,
            roles=_oxt_roles(plan,diagnosis,all_added),recovery=recovery,stock_sha256=stock_sha256,initial=initial)
        tool['detected_missing_segments']=detected_segments
        # Direct native adapter callers receive the same checked contract as the
        # transaction: no path returning a corrected-but-unvalidated derivative.
        validate_repair(source_data,raw,plan,tool_settings={
            'adapter':'residue-altloc-selection-v1','occupancy':'retained',
            'segment_policy':'reviewed charged ends; no modeling','missing_atoms':tool})
        return raw,tool


def _template_coordinates(fixer,name):
    """Only an already loaded stock template; no download or new chemistry."""
    template=fixer._getTemplate(name)
    if template is None:refuse('REPAIR_NEW_GEOMETRY','No loaded stock template for '+name)
    from openmm import unit
    return {a.name:tuple(float(v) for v in template.positions[a.index].value_in_unit(unit.angstrom))
            for a in template.topology.atoms() if a.element is not None and a.element.symbol!='H'}


def _write_geometry(data,positions,*,new_oxt=False):
    """Write only declared new-atom coordinates; keep residue/serial source keys."""
    rows,_,atoms,_,_=_parse(data)
    index={(a['resid'],a['name']):a for a in atoms}
    serial=max((a['serial'] for a in atoms),default=0);insert={}
    for key,xyz in sorted(positions.items()):
        if any(not math.isfinite(v) or not -999.999<=v<=9999.999 for v in xyz):
            refuse('REPAIR_NEW_GEOMETRY','New coordinate exceeds finite PDB fields: '+repr(key))
        fields=''.join(f'{v:8.3f}' for v in xyz)
        if key in index:
            atom=index[key];line=rows[atom['line']];rows[atom['line']]=line[:30]+fields+line[54:]
        elif new_oxt and key[1]=='OXT':
            residue=[a for a in atoms if a['resid']==key[0]]
            if not residue:refuse('REPAIR_IDENTITY','No original residue for planned OXT')
            serial+=1
            if serial>99999:refuse('REPAIR_IDENTITY','OXT serial exceeds PDB capacity')
            source=rows[residue[-1]['line']].rstrip('\r\n').ljust(80)
            line=source[:6]+f'{serial:5d} '+f'{"OXT":^4s}'+source[16:30]+fields+f'{1.:6.2f}'+source[60:76]+' O'+source[78:]+'\n'
            insert[residue[-1]['line']]=line
        else:refuse('REPAIR_IDENTITY','Coordinate update is not an existing planned atom: '+repr(key))
    return ''.join(line+insert.get(i,'') for i,line in enumerate(rows)).encode('ascii')
