"""Explicit internal-gap hypotheses (v2); v1 atom-only semantics stay separate.

Portable validators use only retained bytes and frozen named topology facts.
Placement belongs to an authorized, deadline-bounded stock worker, never here.
All new QC is provisional engineering triage, not a clean/accurate structure claim.
"""
from __future__ import annotations

from copy import deepcopy
import math
import re

from aidd_docking.core.authorization import require_execute_authorized
from aidd_docking.core.digests import sha256_bytes
from .contracts import PreparationError, digest, json_value
from .receptor import SIDECHAINS, VARIANTS, inspect_receptor
from ._model_topology import TOPOLOGY

MODEL_SCHEMA = 'aidd-receptor-model-plan-v2'
REPORT_SCHEMA = 'aidd-receptor-model-report-v2'
MODEL_CLAIM = 'ONE explicitly generated hypothesis; not experimentally validated loop reconstruction or clean receptor'
QC_POLICY = {
    'schema_id':'aidd-internal-gap-qc-v2', 'max_gaps':8, 'max_gap_residues':24,
    'max_total_added_residues':32, 'max_total_heavy_atoms':6000,
    'backbone_angle_min_degrees':90., 'backbone_angle_max_degrees':140.,
    'peptide_angle_min_degrees':95., 'peptide_angle_max_degrees':145.,
    'carbonyl_CO_min_angstrom':1.1, 'carbonyl_CO_max_angstrom':1.5,
    'peptide_planarity_tolerance_degrees':30., 'alpha_volume_min_angstrom3':.05,
    'nonbonded_flag_below_angstrom':2., 'max_reported_flags':256,
    'claim':'Provisional gross geometry triage only, not validated universal safety or loop accuracy',
}


class ModelError(PreparationError):
    def __init__(self, code, message, *, evidence=None):
        super().__init__(code,message,stage='receptor_modeling',blocked=False)
        self.evidence = evidence or {}


def _fail(code, message):
    raise ModelError(code,message)


def is_model_plan(plan):
    return type(plan) is dict and plan.get('schema_id')==MODEL_SCHEMA


def _seal(value):
    return dict(value,self_digest=digest(value))


def _checked_seal(value, schema, fields):
    if type(value) is not dict or set(value)!=set(fields)|{'self_digest'} or value.get('schema_id')!=schema:
        _fail('MODEL_PLAN','Unexpected model contract fields/schema')
    if digest({k:v for k,v in value.items() if k!='self_digest'})!=value['self_digest']:
        _fail('MODEL_PLAN_DIGEST','Model contract digest differs')


def _key(residue, atom):
    return residue+'/'+atom


def _number(residue, chain):
    if type(residue) is not str or not re.fullmatch(re.escape(chain)+r':[1-9]\d{0,3}',residue):
        _fail('MODEL_IDENTIFIER','v2 supports positive numeric residue IDs1..9999 without insertion codes')
    return int(residue.split(':')[1])


def _source_inventory(data):
    from .repair import _parse
    if type(data) is not bytes or not data or len(data)>8*1024*1024:
        _fail('MODEL_SOURCE','Selected PDB bytes must be nonempty and within8 MiB')
    lines,residues,atoms,records,breaks = _parse(data)
    if (len(atoms)>QC_POLICY['max_total_heavy_atoms'] or
        any(a['element']=='H' or a['record']!='ATOM' or a['altloc'] or a['occupancy']!=1 for a in atoms) or
        any(r['name'] not in SIDECHAINS for r in residues.values())):
        _fail('MODEL_SOURCE','Use selected standard heavy-only protein; resolve altloc/occupancy/components explicitly')
    chains = {r['chain'] for r in residues.values()}
    if len(chains)!=1 or len(residues)<2:
        _fail('MODEL_SCOPE','Internal modeling currently supports one selected protein chain only')
    chain = next(iter(chains)); order = list(residues)
    nums = [_number(r,chain) for r in order]
    if nums!=sorted(set(nums)) or set(breaks)-{order[-1]}:
        _fail('MODEL_SCOPE','Observed IDs must be ordered; explicit internal TER needs a separate topology contract')
    if len({_key(a['resid'],a['name']) for a in atoms})!=len(atoms):
        _fail('MODEL_SOURCE','Duplicate source atom')
    if any(line.startswith(('LINK  ','CONECT','SSBOND','ANISOU','SIGATM','SIGUIJ')) for line in lines):
        _fail('MODEL_SOURCE','Unsupported coupled/covalent source records must be resolved explicitly')
    return lines,residues,atoms,chain


def _sequence(source, source_hash, chain, substitutions):
    if type(source) is not bytes or sha256_bytes(source)!=source_hash:
        _fail('MODEL_SEQUENCE_DIGEST','Deposited sequence bytes/hash differ')
    try:
        lines=source.decode('ascii').splitlines()
    except UnicodeError as exc:
        raise ModelError('MODEL_SEQUENCE','Sequence authority must be an ASCII PDB') from exc
    if sum(line.startswith('MODEL ') for line in lines)>1:
        _fail('MODEL_SEQUENCE','Select a single-model deposited sequence authority')
    if type(substitutions) is not list:
        _fail('MODEL_SEQUENCE','Explicit substitution list required')
    changes={}
    for item in substitutions:
        if (type(item) is not dict or set(item)!={'residue','source_name','selected_name'} or
            item['residue'] in changes or item['selected_name'] not in SIDECHAINS or
            type(item['source_name']) is not str or not re.fullmatch('[A-Z0-9]{3}',item['source_name'])):
            _fail('MODEL_SEQUENCE','Invalid/duplicate explicit selected-source substitution')
        _number(item['residue'],chain); changes[item['residue']]=item
    observed={}; missing={}; seq=[]; seq_rows=[]
    for line in lines:
        if line.startswith(('ATOM  ','HETATM')) and len(line)>=27 and line[21]==chain:
            resid=chain+':'+line[22:26].strip()+line[26].strip(); name=line[17:20].strip()
            if resid in observed and observed[resid]!=name:
                _fail('MODEL_SEQUENCE','Authority has ambiguous residue identities')
            observed[resid]=name
        match=re.match(r'^REMARK 465\s+([A-Z]{3})\s+'+re.escape(chain)+r'\s+([1-9]\d{0,3})\s*$',line)
        if match:
            resid=chain+':'+match[2]
            if resid in missing:
                _fail('MODEL_SEQUENCE','Duplicate missing-residue authority record')
            missing[resid]=match[1]
        if line.startswith('SEQRES') and len(line)>=20 and line[11]==chain:
            try:seq_rows.append((int(line[7:10]),int(line[13:17])))
            except ValueError as exc:raise ModelError('MODEL_SEQUENCE','Invalid SEQRES counters') from exc
            seq.extend(line[19:].split())
    if (not seq_rows or [i for i,_ in seq_rows]!=list(range(1,len(seq_rows)+1)) or
        any(count!=len(seq) for _,count in seq_rows)):
        _fail('MODEL_SEQUENCE','Complete ordered SEQRES with matching declared count is required')
    return observed,missing,seq,changes


def topology(data, plan):
    """Reconstruct exact intended names/order/edges without native dependencies."""
    _,original,atoms,chain=_source_inventory(data)
    sequence=plan['sequence_source']
    if type(sequence) is not dict or set(sequence)!={'pdb','sha256','chain','substitutions'} or sequence['chain']!=chain:
        _fail('MODEL_SEQUENCE','Sequence selector differs from selected receptor')
    if type(sequence['pdb']) is not str or len(sequence['pdb'])>8*1024*1024:
        _fail('MODEL_SEQUENCE','Bounded deposited PDB bytes are required')
    observed,missing,seq,changes=_sequence(sequence['pdb'].encode('ascii'),sequence['sha256'],chain,sequence['substitutions'])
    for resid,record in original.items():
        actual=observed.get(resid)
        if resid in changes:
            item=changes[resid]
            if actual!=item['source_name'] or record['name']!=item['selected_name']:
                _fail('MODEL_SEQUENCE','Explicit source modification does not match actual identities')
        elif actual!=record['name']:
            _fail('MODEL_SEQUENCE','Selected receptor identity differs from deposited source at '+resid)
    if set(changes)-set(original):
        _fail('MODEL_SEQUENCE','Substitution must reference an actually retained residue')
    gaps=plan['gaps']; order=list(original); inserts={}; modeled={}
    if type(gaps) is not list or not 0<len(gaps)<=QC_POLICY['max_gaps']:
        _fail('MODEL_GAPS','Explicit bounded internal gaps required')
    prior=-1
    for gap in gaps:
        if type(gap) is not dict or set(gap)!={'left','right','residues'}:
            _fail('MODEL_GAPS','Unexpected gap fields')
        left,right=gap['left'],gap['right']
        if left not in original or right not in original or order.index(right)!=order.index(left)+1 or order.index(left)<=prior:
            _fail('MODEL_ANCHORS','Distinct ordered adjacent observed anchors required')
        prior=order.index(left); values=gap['residues']
        if type(values) is not list or not 0<len(values)<=QC_POLICY['max_gap_residues']:
            _fail('MODEL_GAPS','Internal gap length exceeds bounded support')
        lo,hi=_number(left,chain),_number(right,chain)
        expected=[chain+':'+str(i) for i in range(lo+1,hi)]
        if len(expected)!=len(values):_fail('MODEL_IDENTIFIER','Explicit missing IDs do not exactly span both retained anchors')
        for resid,item in zip(expected,values):
            if (type(item) is not dict or set(item)!={'id','name'} or item['id']!=resid or
                item['name'] not in SIDECHAINS or missing.get(resid)!=item['name'] or resid in observed or resid in modeled):
                _fail('MODEL_SEQUENCE','Added identity not uniquely absent and supported by REMARK465')
            modeled[resid]=item['name']
        inserts[left]=values
    if len(modeled)>QC_POLICY['max_total_added_residues']:
        _fail('MODEL_GAPS','Total modeled residues exceeds bounded support')
    full=[]; names={r:v['name'] for r,v in original.items()}
    for resid in order:
        full.append(resid)
        for item in inserts.get(resid,[]):
            full.append(item['id']);names[item['id']]=item['name']
    # SEQRES is independent sequence authority as well as numbered missing records.
    normalize={item['source_name']:item['selected_name'] for item in changes.values()}
    if any(a!=b and normalize.get(a)!=b for a,b in ((v['source_name'],v['selected_name']) for v in changes.values())):
        _fail('MODEL_SEQUENCE','Conflicting sequence modification normalization')
    seq=[normalize.get(name,name) for name in seq]; wanted=[names[r] for r in full]
    matches=[i for i in range(len(seq)-len(wanted)+1) if seq[i:i+len(wanted)]==wanted]
    if len(matches)!=1:
        _fail('MODEL_SEQUENCE','Selected modeled sequence must align uniquely and contiguously to deposited SEQRES')
    expected={}
    for resid in full:
        expected.update({_key(resid,name):element for name,element in TOPOLOGY['residues'][names[resid]]['atoms'].items()})
    expected[_key(full[-1],'OXT')]='O'
    source={_key(a['resid'],a['name']):a for a in atoms}
    if set(source)-set(expected) or any(k not in source for r in original for k in (_key(r,n) for n in ('N','CA','C','O'))):
        _fail('MODEL_SOURCE_TOPOLOGY','No original atom deletion or missing observed backbone is supported')
    if len(expected)>QC_POLICY['max_total_heavy_atoms']:
        _fail('MODEL_SCOPE','Modeled atom inventory exceeds finite bound')
    edges=set()
    for resid in full:
        for a,b in TOPOLOGY['residues'][names[resid]]['bonds']:
            edges.add(tuple(sorted((_key(resid,a),_key(resid,b)))))
    edges.add(tuple(sorted((_key(full[-1],'C'),_key(full[-1],'OXT')))))
    edges.update(tuple(sorted((_key(a,'C'),_key(b,'N')))) for a,b in zip(full,full[1:]))
    target=plan['target_state']
    if type(target) is not dict or set(target)!={'chains','templates','termini','disulfides','ionization_confirmed'}:
        _fail('MODEL_STATE','Explicit complete intended modeled target state required')
    if (target['chains']!=[chain] or target['ionization_confirmed'] is not True or
        target['termini']!={chain:{'n':'charged','c':'charged'}} or type(target['templates']) is not dict or
        set(target['templates'])!=set(full) or type(target['disulfides']) is not list):
        _fail('MODEL_STATE','Target state must cover original PLUS explicitly modeled residues')
    for i,resid in enumerate(full):
        prefix='N' if i==0 else 'C' if i==len(full)-1 else ''
        if target['templates'][resid] not in {prefix+v for v in VARIANTS.get(names[resid],{names[resid]})}:
            _fail('MODEL_STATE','Wrong residue/variant/terminal target template at '+resid)
    paired=set();declared=set()
    for pair in target['disulfides']:
        if (type(pair) is not list or len(pair)!=2 or len(set(pair))!=2 or any(r not in original or r in paired for r in pair) or
            any(not target['templates'][r].endswith('CYX') for r in pair)):
            _fail('MODEL_STATE','Only explicit retained-source disulfides are supported; never infer modeled disulfides')
        first,second=(_key(r,'SG') for r in pair)
        if first not in source or second not in source or not 1.5<=math.dist(source[first]['xyz'],source[second]['xyz'])<=2.5:
            _fail('MODEL_STATE','Declared disulfide contradicts retained SG geometry')
        edge=tuple(sorted((first,second)));edges.add(edge);declared.add(edge);paired.update(pair)
    if paired!={r for r,t in target['templates'].items() if t.endswith('CYX')}:
        _fail('MODEL_STATE','Every CYX must belong to an explicitly supported pair')
    sulfurs=[k for k in source if k.endswith('/SG')]
    for i,a in enumerate(sulfurs):
        for b in sulfurs[i+1:]:
            if math.dist(source[a]['xyz'],source[b]['xyz'])<=2.5 and tuple(sorted((a,b))) not in declared:
                _fail('MODEL_STATE','Close retained sulfurs need an explicit state declaration')
    return {'order':full,'names':names,'modeled':modeled,'atoms':expected,'edges':sorted(edges),'source_atoms':source,'chain':chain}


def create_model_plan(data, *, sequence_data, sequence_sha256, chain, gaps, target_state,
                      site, reviewed_by, review_reason, substitutions=(), timeout_seconds=1800):
    from .repair import diagnose_receptor
    _source_inventory(data)
    if type(sequence_data) is not bytes or not sequence_data or len(sequence_data)>8*1024*1024:
        _fail('MODEL_SEQUENCE','Deposited PDB bytes must be nonempty and within8 MiB')
    diagnosis=diagnose_receptor(data,site=site)
    payload={'schema_id':MODEL_SCHEMA,'source_sha256':sha256_bytes(data),
        'sequence_source':{'pdb':sequence_data.decode('ascii'),'sha256':sequence_sha256,'chain':chain,'substitutions':list(substitutions)},
        'gaps':gaps,'target_state':target_state,'site':diagnosis['site'],'diagnosis_digest':diagnosis['self_digest'],
        'preservation_policy':diagnosis['policy'],'qc_policy':deepcopy(QC_POLICY),'topology_digest':digest(TOPOLOGY),
        'timeout_seconds':timeout_seconds,'reviewed_by':reviewed_by,'review_reason':review_reason,
        'model_claim':MODEL_CLAIM}
    plan=_seal(json_value(payload));validate_model_plan(data,plan);return plan


def _validate_model_plan(data,plan,*,state=None):
    from .repair import _site, diagnose_receptor, RepairPolicy
    fields={'schema_id','source_sha256','sequence_source','gaps','target_state','site','diagnosis_digest',
            'preservation_policy','qc_policy','topology_digest','timeout_seconds','reviewed_by','review_reason','model_claim'}
    _checked_seal(plan,MODEL_SCHEMA,fields)
    if plan['source_sha256']!=sha256_bytes(data) or plan['topology_digest']!=digest(TOPOLOGY):
        _fail('MODEL_PLAN_DIGEST','Original receptor/topology authority differs')
    if digest(plan['qc_policy'])!=digest(QC_POLICY) or digest(plan['preservation_policy'])!=digest(RepairPolicy().__dict__):
        _fail('MODEL_POLICY','Existing preservation thresholds and provisional v2 criteria are fixed')
    if type(plan['timeout_seconds']) not in (int,float) or not math.isfinite(plan['timeout_seconds']) or not 0<plan['timeout_seconds']<=1800:
        _fail('MODEL_POLICY','One worker has a finite positive deadline <=1800 seconds; no retry')
    if any(type(plan[k]) is not str or not plan[k].strip() for k in ('reviewed_by','review_reason','model_claim')):
        _fail('MODEL_REVIEW','Explicit state/modeling assumptions and author identity required')
    if plan['model_claim']!=MODEL_CLAIM:
        _fail('MODEL_CLAIM','Model accuracy/clean-receptor claims cannot replace the fixed hypothesis boundary')
    site=_site(plan['site'])
    if site is None or (not site.ligand_heavy_coordinates and site.box_center is None):
        _fail('MODEL_SITE_REQUIRED','Supply a provenance-bound pocket context; unknown pocket geometry cannot be called clean')
    diagnosis=diagnose_receptor(data,site=site)
    if diagnosis['self_digest']!=plan['diagnosis_digest']:
        _fail('MODEL_PLAN_DIGEST','Original source diagnosis/site changed')
    allowed={'fragment_break','missing_atoms','termini','ionization'}
    if any(i['code'] not in allowed for i in diagnosis['issues']):
        _fail('MODEL_UNRESOLVED_SOURCE','Resolve other original chemistry/occupancy/numbering/connection issues separately')
    if {tuple(i['residues']) for i in diagnosis['issues'] if i['code']=='fragment_break'}!={(g['left'],g['right']) for g in plan['gaps']}:
        _fail('MODEL_ANCHORS','Model exactly the diagnosed internal breaks, without hiding or inventing any')
    info=topology(data,plan)
    if state is not None and state!=dict(plan['target_state'],source_sha256=plan['source_sha256']):
        _fail('MODEL_STATE','Request must declare the intended expanded modeled state and ORIGINAL input digest')
    return diagnosis


def validate_model_plan(data,plan,*,state=None):
    try:
        return _validate_model_plan(data,plan,state=state)
    except PreparationError:
        raise
    except (ValueError,TypeError,KeyError,AttributeError,UnicodeError,OverflowError) as exc:
        raise ModelError('MODEL_PLAN','Malformed model contract: '+str(exc)) from exc


def _sub(a,b):return tuple(x-y for x,y in zip(a,b))
def _dot(a,b):return sum(x*y for x,y in zip(a,b))
def _cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def _volume(coords):return _dot(_sub(coords['N'],coords['CA']),_cross(_sub(coords['C'],coords['CA']),_sub(coords['CB'],coords['CA'])))


def _angle(a,b,c):
    x,y=_sub(a,b),_sub(c,b);denom=math.sqrt(_dot(x,x)*_dot(y,y))
    return None if denom<1e-12 else math.degrees(math.acos(max(-1.,min(1.,_dot(x,y)/denom))))


def _dihedral(a,b,c,d):
    x,y,z=_sub(b,a),_sub(c,b),_sub(d,c);n,m=_cross(x,y),_cross(y,z)
    denom=math.sqrt(_dot(n,n)*_dot(m,m))
    return None if denom<1e-12 else math.degrees(math.acos(max(-1.,min(1.,_dot(n,m)/denom))))


def model_qc(data, derived, plan):
    from .repair import _parse, _site, _distances, RepairPolicy
    info=topology(data,plan);_,residues,atoms,_,breaks=_parse(derived)
    after={_key(a['resid'],a['name']):a for a in atoms};before=info['source_atoms'];policy=RepairPolicy()
    if (len(after)!=len(atoms) or set(after)!=set(info['atoms']) or list(residues)!=info['order'] or
        any(residues[r]['name']!=info['names'][r] for r in residues) or set(breaks)-{info['order'][-1]}):
        _fail('MODEL_INVENTORY','Exact original-plus-modeled atom/residue inventory/order/connectivity boundaries required')
    mapping=[];deltas=[]
    for k,a in before.items():
        b=after[k];delta=max(abs(x-y) for x,y in zip(a['xyz'],b['xyz']))
        if ((a['resname'],a['element'],a['occupancy'],a['record'])!=(b['resname'],b['element'],b['occupancy'],b['record']) or
            b['altloc'] or delta>policy.retained_atom_max_axis_delta_angstrom+1e-9):
            _fail('MODEL_RETAINED_ATOM','Original atom identity/occupancy/coordinate preservation failed')
        mapping.append({'residue':a['resid'],'atom_name':a['name'],'source_serial':a['serial'],'derived_serial':b['serial'],'element':a['element']})
        deltas.append({'residue':a['resid'],'atom_name':a['name'],'max_axis_angstrom':delta})
    added=set(after)-set(before)
    if any(a['element']!=info['atoms'][k] or a['occupancy']!=1 or a['altloc'] or a['record']!='ATOM' for k,a in after.items()):
        _fail('MODEL_INVENTORY','Modeled/retained atom chemistry or occupancy mismatch')
    flags=[];count=0
    def flag(code,**details):
        nonlocal count
        count+=1
        if len(flags)<QC_POLICY['max_reported_flags']:flags.append(dict(code=code,**details))
    edges=set(info['edges']);adj={k:set() for k in after}
    for a,b in edges:adj[a].add(b);adj[b].add(a)
    for a,b in info['edges']:
        if a in added or b in added:
            distance=math.dist(after[a]['xyz'],after[b]['xyz'])
            peptide=a.endswith('/C') and b.endswith('/N') or b.endswith('/C') and a.endswith('/N')
            low,high=(policy.peptide_CN_min_angstrom,policy.peptide_CN_max_angstrom) if peptide else (policy.added_bond_min_angstrom,policy.added_bond_max_angstrom)
            if not low-1e-9<=distance<=high+1e-9:flag('bond_length',atoms=[a,b],distance_angstrom=distance,limits=[low,high])
            if a.rsplit('/',1)[0]==b.rsplit('/',1)[0] and {a.rsplit('/',1)[1],b.rsplit('/',1)[1]}=={'C','O'}:
                if not QC_POLICY['carbonyl_CO_min_angstrom']<=distance<=QC_POLICY['carbonyl_CO_max_angstrom']:
                    flag('carbonyl_length',atoms=[a,b],distance_angstrom=distance)
    closure=[]
    for gap in plan['gaps']:
        ids=[gap['left']]+[v['id'] for v in gap['residues']]+[gap['right']]
        for a,b in zip(ids,ids[1:]):
            c,n=after[_key(a,'C')]['xyz'],after[_key(b,'N')]['xyz'];distance=math.dist(c,n)
            closure.append({'left':a,'right':b,'CN_angstrom':distance})
            if not policy.peptide_CN_min_angstrom-1e-9<=distance<=policy.peptide_CN_max_angstrom+1e-9:
                flag('peptide_closure',left=a,right=b,distance_angstrom=distance)
            omega=_dihedral(after[_key(a,'CA')]['xyz'],c,n,after[_key(b,'CA')]['xyz'])
            # A cis peptide is flagged even for Pro: explicit review is required,
            # never an automatic universal "safe" assumption.
            if omega is None or abs(180-omega)>QC_POLICY['peptide_planarity_tolerance_degrees']:
                flag('peptide_planarity_or_cis',left=a,right=b,omega_degrees=omega)
            for label,points in [('CA_C_N',(after[_key(a,'CA')]['xyz'],c,n)),
                                 ('C_N_CA',(c,n,after[_key(b,'CA')]['xyz']))]:
                angle=_angle(*points)
                if angle is None or not QC_POLICY['peptide_angle_min_degrees']<=angle<=QC_POLICY['peptide_angle_max_degrees']:
                    flag('peptide_angle',left=a,right=b,angle=label,degrees=angle)
            plane=_dihedral(after[_key(a,'O')]['xyz'],c,n,after[_key(b,'CA')]['xyz'])
            if plane is None or min(plane,180-plane)>QC_POLICY['peptide_planarity_tolerance_degrees']:
                flag('carbonyl_peptide_plane',left=a,right=b,degrees=plane)
    for resid,name in info['modeled'].items():
        coords={n:after[_key(resid,n)]['xyz'] for n in ('N','CA','C')}
        angle=_angle(coords['N'],coords['CA'],coords['C'])
        if angle is None or not QC_POLICY['backbone_angle_min_degrees']<=angle<=QC_POLICY['backbone_angle_max_degrees']:
            flag('alpha_angle',residue=resid,angle_degrees=angle)
        if name!='GLY':
            coords['CB']=after[_key(resid,'CB')]['xyz'];volume=_volume(coords);authority=_volume(TOPOLOGY['residues'][name]['alpha_template'])
            if abs(volume)<QC_POLICY['alpha_volume_min_angstrom3'] or volume*authority<=0:
                flag('alpha_chirality_or_degeneracy',residue=resid,signed_volume_angstrom3=volume)
        if name in ('ILE','THR'):
            center=after[_key(resid,'CB')]['xyz'];neighbors=('CA','CG1','CG2') if name=='ILE' else ('CA','OG1','CG2')
            vectors=[_sub(after[_key(resid,n)]['xyz'],center) for n in neighbors]
            volume=_dot(vectors[0],_cross(vectors[1],vectors[2]))
            template=TOPOLOGY['residues'][name]['beta_template']
            reference=[_sub(template[n],template['CB']) for n in neighbors]
            authority=_dot(reference[0],_cross(reference[1],reference[2]))
            if abs(volume)<QC_POLICY['alpha_volume_min_angstrom3'] or volume*authority<=0:
                flag('beta_chirality_or_degeneracy',residue=resid,signed_volume_angstrom3=volume)
        # Complete graph ring edges above are checked, not a tree-only sidechain.
    site=_site(plan['site'])
    pocket={k for k,a in after.items() if _distances([a],site,policy)['triage']=='near'}
    keys=list(after)
    for i,a in enumerate(keys):
        excluded=adj[a]|{a}
        for neighbor in adj[a]:excluded|=adj[neighbor]
        for b in keys[i+1:]:
            distance=math.dist(after[a]['xyz'],after[b]['xyz'])
            if (a in added or b in added) and distance<policy.new_atom_min_separation_angstrom:
                flag('severe_new_atom_overlap',atoms=[a,b],distance_angstrom=distance)
            if b in excluded:continue
            if (a in added or b in added or a in pocket or b in pocket) and distance<QC_POLICY['nonbonded_flag_below_angstrom']:
                flag('provisional_nonbonded_contact',atoms=[a,b],distance_angstrom=distance,
                     pocket_local=a in pocket or b in pocket)
    qc={'schema_id':'aidd-receptor-model-qc-v2','status':'provisional_checks_passed' if count==0 else 'unresolved_geometry',
        'flags':flags,'flag_count':count,'flags_truncated':count>len(flags),'closure':closure,
        'criteria':deepcopy(QC_POLICY),'claim':'ONE model hypothesis; no experimental accuracy/clean-receptor/chemical-method acceptance'}
    return info,after,mapping,deltas,qc


def validate_model_repair(data,derived,plan,*,tool_settings=None):
    diagnosis=validate_model_plan(data,plan)
    info,after,mapping,deltas,qc=model_qc(data,derived,plan)
    if tool_settings is None:
        _fail('MODEL_EXECUTION_EVIDENCE','Require bounded worker record; geometry alone is not native execution evidence')
    from .model_worker import validate_worker_settings
    validate_worker_settings(tool_settings,plan,info,derived)
    if qc['flag_count']:
        raise ModelError('MODEL_QC_UNRESOLVED','Model retained but provisional geometry flags block downstream preparation',evidence={'model_qc':qc})
    state=dict(plan['target_state'],source_sha256=sha256_bytes(derived))
    record=inspect_receptor(derived,state,_reviewed_topology=[info['order']])
    modeled=[{'residue':r,'name':name,'source':'explicit deposited sequence; stock generated coordinates',
              'anchors':[g['left'],g['right']]} for g in plan['gaps'] for r,name in info['modeled'].items() if r in {v['id'] for v in g['residues']}]
    report={'schema_id':REPORT_SCHEMA,'source_sha256':sha256_bytes(data),'derived_sha256':sha256_bytes(derived),
        'plan_digest':plan['self_digest'],'sequence_sha256':plan['sequence_source']['sha256'],
        'disposition':'modeled_hypothesis_provisional_qc','model_claim':plan['model_claim'],
        'modeled_residues':modeled,'added_atoms':[{'residue':k.split('/')[0],'atom_name':k.split('/')[1],
            'element':after[k]['element'],'origin':'modeled_residue' if after[k]['resid'] in info['modeled'] else 'missing_original_residue_atom'} for k in sorted(set(after)-set(info['source_atoms']))],
        'deleted_atoms':[],'retained_atom_map':mapping,'coordinate_deltas':deltas,
        'complete_heavy_inventory':sorted(info['atoms']),'connectivity':[list(e) for e in info['edges']],
        'derived_state':state,'model_qc':qc,'tool_settings':tool_settings,
        'accepted_unrepaired_issues':[i for i in diagnosis['issues'] if i['code'] in ('termini','ionization')],
        'warnings':['Modeled loops are ONE generated hypothesis, not accurate reconstruction or clean receptor acceptance.']}
    return record,_seal(report)


def execute_model_repair(data,plan,*,authorization,adapter=None,work_dir=None):
    require_execute_authorized(authorization);validate_model_plan(data,plan)
    from .model_worker import BoundedModelAdapter
    # The existing v1 PDBFixer marker is a route selector, not proof of trust.
    from .repair import PDBFixerAdapter
    if type(adapter) is PDBFixerAdapter:adapter=BoundedModelAdapter()
    if not callable(getattr(adapter,'prepare_model',None)):
        _fail('MODEL_ADAPTER_REQUIRED','Use a bounded model worker adapter, not an atom-only callback')
    derived,settings=adapter.prepare_model(data,plan=plan,authorization=authorization,work_dir=work_dir)
    from .model_worker import write_owned
    try:
        try:
            _,_,_,_,qc=model_qc(data,derived,plan)
        except PreparationError as exc:
            qc={'schema_id':'aidd-receptor-model-qc-v2','status':'not_assessed',
                'failure':{'code':exc.code,'message':str(exc)},'candidate_sha256':sha256_bytes(derived)}
            if work_dir is not None:write_owned(work_dir,'receptor_model_qc.json',qc)
            raise
        if work_dir is not None:write_owned(work_dir,'receptor_model_qc.json',json_value(qc))
        record,report=validate_model_repair(data,derived,plan,tool_settings=settings)
    except PreparationError as exc:
        try:
            worker_evidence=json_value(settings['worker'])
        except (PreparationError,TypeError,KeyError):
            from aidd_docking.entry._io import evidence_snapshot
            worker_evidence={'unvalidated_return':evidence_snapshot(settings)}
        evidence=dict(getattr(exc,'evidence',{}),model_worker=worker_evidence,model_qc=qc,
                      model_worker_evidence_status='returned_not_accepted_for_downstream',
                      candidate_sha256=sha256_bytes(derived))
        raise ModelError(exc.code,str(exc),evidence=evidence) from exc
    return derived,record,report
