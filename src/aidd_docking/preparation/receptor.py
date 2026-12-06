"""Read-only PDB diagnosis; no cleanup, residue deletion or heavy-atom repair."""
from __future__ import annotations

from dataclasses import dataclass
import math
import re
from .contracts import PreparationError, digest, json_value
from aidd_docking.core.digests import sha256_bytes
from .connectivity import (
    DISULFIDE_MIN_ANGSTROM, DISULFIDE_MAX_ANGSTROM, receptor_connectivity, require_pairs,
)

SIDECHAINS = {
 'ALA':'CB', 'ARG':'CB CG CD NE CZ NH1 NH2', 'ASN':'CB CG OD1 ND2',
 'ASP':'CB CG OD1 OD2', 'CYS':'CB SG', 'GLN':'CB CG CD OE1 NE2',
 'GLU':'CB CG CD OE1 OE2', 'GLY':'', 'HIS':'CB CG ND1 CD2 CE1 NE2',
 'ILE':'CB CG1 CG2 CD1', 'LEU':'CB CG CD1 CD2', 'LYS':'CB CG CD CE NZ',
 'MET':'CB CG SD CE', 'PHE':'CB CG CD1 CD2 CE1 CE2 CZ', 'PRO':'CB CG CD',
 'SER':'CB OG', 'THR':'CB OG1 CG2', 'TRP':'CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2',
 'TYR':'CB CG CD1 CD2 CE1 CE2 CZ OH', 'VAL':'CB CG1 CG2',
}
VARIANTS = {'HIS': {'HID', 'HIE', 'HIP'}, 'CYS': {'CYS', 'CYX'}, 'ASP': {'ASP', 'ASH'},
            'GLU': {'GLU', 'GLH'}, 'LYS': {'LYS', 'LYN'}}

STANDARD_STATE_PRESET = 'standard_charged_v1'


def expand_receptor_state(data, declaration, *, segments):
    """Compile an explicitly selected preset into the EXISTING exact state table.

    This is declaration expansion, not protonation/charge assignment or pH
    prediction. Standard template names/variants come from the same mappings as
    inspect_receptor. HIS/CYS require explicit base variants; charged endpoints
    come from the declared policy/termini and the existing planned topology.
    """
    def fail(code,message):
        raise PreparationError(code,message,stage='receptor_state')
    value=json_value(declaration)
    fields={'source_sha256','chains','template_policy','termini','disulfides','ionization_confirmed'}
    if type(value) is not dict or set(value)!=fields:
        fail('RECEPTOR_STATE_PRESET','Use compact template_policy OR full templates, never both; retain all source/state declarations')
    policy=value['template_policy']
    if type(policy) is not dict or set(policy)!={'preset','overrides'} or policy['preset']!=STANDARD_STATE_PRESET:
        fail('RECEPTOR_STATE_PRESET','Choose standard_charged_v1 explicitly and supply sparse base-template overrides')
    if type(policy['overrides']) is not dict or any(type(k) is not str or type(v) is not str for k,v in policy['overrides'].items()):
        fail('RECEPTOR_STATE_OVERRIDE','Overrides must map exact residue IDs to supported base-template names')
    if value['source_sha256']!=sha256_bytes(data):
        fail('RECEPTOR_STATE_DIGEST','Compact state must bind the exact original receptor SHA256')
    # Shared immutable inventory; do not introduce another PDB/state parser.
    from .repair import _parse
    _,residues,_,_,_=_parse(data)
    observed_chains=list(dict.fromkeys(r['chain'] for r in residues.values()))
    if (type(value['chains']) is not list or value['chains']!=observed_chains or
        type(value['ionization_confirmed']) is not bool):
        fail('RECEPTOR_STATE_PRESET','Declare the exact source chains/order and an explicit ionization confirmation boolean')
    if value['termini']!={c:{'n':'charged','c':'charged'} for c in observed_chains}:
        fail('RECEPTOR_TERMINI','This chosen preset requires explicitly declared charged N/C termini for each chain; no terminal charge is inferred')
    if (type(segments) is not list or not segments or any(type(s) is not list or len(s)<2 for s in segments)
        or [r for s in segments for r in s]!=list(residues)
        or any(len({residues[r]['chain'] for r in s})!=1 for s in segments)):
        fail('RECEPTOR_STATE_TOPOLOGY','Use the existing ordered source segments covering all residues, at least two residues per fragment')
    overrides=policy['overrides']
    unknown=set(overrides)-set(residues)
    if unknown:
        fail('RECEPTOR_STATE_OVERRIDE','Override IDs are absent from the source: '+str(sorted(unknown)))
    bases={};origins={}
    for resid,residue in residues.items():
        name=residue['name']
        if name not in SIDECHAINS or any(a['record']!='ATOM' for a in residue['atoms']):
            fail('RECEPTOR_STATE_UNSUPPORTED',resid+' '+name+' needs supported explicit chemistry/component treatment; a preset cannot normalize it')
        if name in ('HIS','CYS') and resid not in overrides:
            fail('RECEPTOR_STATE_CHOICE',resid+' '+name+' requires an explicit base-template choice from '+str(sorted(VARIANTS[name]))+'; no pH, tautomer or cystine inference')
        base=overrides.get(resid,name)
        if base not in VARIANTS.get(name,{name}):
            fail('RECEPTOR_STATE_OVERRIDE',resid+' '+name+' cannot use '+base+'; choose a BASE variant from '+str(sorted(VARIANTS.get(name,{name})))+' (terminal prefixes come from declared charged topology)')
        bases[resid]=base;origins[resid]='explicit_override' if resid in overrides else 'selected_standard_preset'
    pairs=value['disulfides'];paired=set()
    if type(pairs) is not list:
        fail('RECEPTOR_DISULFIDE','Declare explicit disulfide residue pairs, or an explicit empty list')
    for pair in pairs:
        if (type(pair) is not list or len(pair)!=2 or any(type(r) is not str or r not in bases for r in pair)
            or pair[0]==pair[1] or any(r in paired or bases[r]!='CYX' for r in pair)):
            fail('RECEPTOR_STATE_CONFLICT','Disulfide pairs must be unique source CYS residues with explicit CYX overrides on BOTH residues; no automatic oxidation')
        paired.update(pair)
    if paired!={r for r,b in bases.items() if b=='CYX'}:
        fail('RECEPTOR_STATE_CONFLICT','Every explicit CYX override needs a matching declared disulfide pair; existing geometry checks still apply')
    templates={};assignments=[]
    for segment in segments:
        for index,resid in enumerate(segment):
            prefix='N' if index==0 else 'C' if index==len(segment)-1 else ''
            template=prefix+bases[resid];templates[resid]=template
            assignments.append({'residue':resid,'source_residue_name':residues[resid]['name'],
                'base_template':bases[resid],'terminal_prefix':prefix,'template':template,'origin':origins[resid]})
    expanded={k:value[k] for k in fields-{'template_policy'}}
    expanded['templates']=templates
    record={'schema_id':'aidd-receptor-state-expansion-v1','source_sha256':sha256_bytes(data),
        'declaration':value,'segments':segments,'expanded_state':expanded,'assignments':assignments,
        'assumptions':{'preset':STANDARD_STATE_PRESET,
            'ordinary_templates':'Existing standard residue names; ASP/GLU acidic, LYS/ARG basic template assumptions explicitly selected, not pH prediction',
            'endpoints':'Charged templates only, from explicit termini and existing recorded segments',
            'HIS_CYS':'Explicit base variants required; no tautomer or disulfide inference',
            'pH_inference':False,'coordinate_or_residue_name_changes':False}}
    record=json_value(record);record['self_digest']=digest(record)
    return json_value(expanded),record


def validate_state_expansion(data, record, *, state=None, segments=None):
    """Portable source/recipe/table check; self digests are not authentication."""
    try:
        if type(record) is not dict:
            raise ValueError('State expansion must be a JSON object')
        actual_segments=record['segments'] if segments is None else segments
        expanded,expected=expand_receptor_state(data,record['declaration'],segments=actual_segments)
        if digest(record)!=digest(expected) or (state is not None and digest({'state':state})!=digest({'state':expanded})):
            raise ValueError('Source/preset/override/topology/assignment/expanded state disagree')
        return expanded
    except (TypeError,KeyError,ValueError) as exc:
        if isinstance(exc,PreparationError):raise
        raise PreparationError('RECEPTOR_STATE_EXPANSION',str(exc),stage='receptor_state') from exc


@dataclass(frozen=True)
class ReceptorAtom:
    key: tuple[str, str, str, str]
    element: str
    xyz: tuple[float, float, float]
    residue_name: str
    occupancy: float = 1.0


@dataclass(frozen=True)
class ReceptorRecord:
    atoms: tuple[ReceptorAtom, ...]
    templates: dict
    chains: tuple[str, ...]
    segments: tuple[tuple[str, ...], ...] = ()
    unobserved_model: dict | None = None
    disulfides: tuple[tuple[str, str], ...] = ()


def inspect_receptor(data: bytes, state: dict, *, _reviewed_topology=None, _accepted_occupancy=False, _unobserved_occupancy_profile=None) -> ReceptorRecord:
    def refuse(code, msg):
        raise PreparationError(code, msg, stage='receptor')
    from .occupancy import checked_profile, unobserved_inventory
    profile=checked_profile(_unobserved_occupancy_profile)
    required = {'source_sha256', 'chains', 'templates', 'termini', 'disulfides', 'ionization_confirmed'}
    if set(state) != required or state['ionization_confirmed'] is not True:
        refuse('RECEPTOR_STATE', 'Declare digest, exact chains/templates/termini/disulfides and confirm ionization')
    chains, templates = state['chains'], state['templates']
    if not isinstance(chains, list) or not chains or len(set(chains)) != len(chains) or any(not isinstance(c,str) or not re.fullmatch('[A-Za-z0-9]', c) for c in chains):
        refuse('RECEPTOR_CHAINS', 'Provide a unique explicit list of one-character chains')
    if not isinstance(templates, dict) or not isinstance(state['termini'], dict) or not isinstance(state['disulfides'], list):
        refuse('RECEPTOR_STATE', 'Invalid receptor state declaration types')
    if state['termini'] != {c: {'n': 'charged', 'c': 'charged'} for c in chains}:
        refuse('RECEPTOR_TERMINI', 'Initial adapter supports explicitly declared charged N/C termini only')
    try:
        lines = data.decode('ascii').splitlines()
        if sum(line.startswith('MODEL ') for line in lines) > 1:
            refuse('RECEPTOR_MODEL', 'Supply exactly one already-selected model')
        if any(line.startswith('HETATM') for line in lines):
            refuse('RECEPTOR_COMPONENT', 'Heterogens/covalent-link records require reviewed supported input; nothing is deleted')
        models=[i for i,line in enumerate(lines) if line.startswith('MODEL ')]
        ends=[i for i,line in enumerate(lines) if line.startswith('ENDMDL')]
        if models and (len(ends)!=1 or models[0]>=ends[0] or any(line.startswith('ATOM  ') and not models[0]<i<ends[0] for i,line in enumerate(lines))):
            refuse('RECEPTOR_MODEL', 'ATOM records must belong to the single selected model')
        if ends and not models:
            refuse('RECEPTOR_MODEL', 'ENDMDL without selected MODEL')
        atoms, residues, serials, keys, seen_chains = [], {}, set(), set(), []
        terminated=set(); current_chain=None
        for line in lines:
            if line.startswith('TER') and current_chain is not None:
                terminated.add(current_chain)
            if not line.startswith('ATOM  '):
                continue
            if len(line) < 78 or line[16] != ' ':
                refuse('RECEPTOR_ALTLOC', 'Resolve alternate locations and provide complete PDB columns')
            serial = int(line[6:11]); name = line[12:16].strip(); residue = line[17:20].strip()
            chain = line[21]
            if _reviewed_topology is None and (chain in terminated or (current_chain is not None and chain != current_chain and chain in seen_chains)):
                refuse('RECEPTOR_CHAIN_BREAK', 'Resolve internal chain breaks/terminal selection explicitly')
            current_chain=chain
            number = line[22:26].strip(); insertion = line[26].strip()
            int(number)
            if not re.fullmatch(r'-?\d+', number) or (insertion and not re.fullmatch('[A-Za-z]', insertion)):
                refuse('RECEPTOR_RESIDUE_ID', 'Unsupported residue identifier')
            xyz = tuple(float(line[a:b]) for a,b in ((30,38),(38,46),(46,54)))
            occupancy = float(line[54:60]); element = line[76:78].strip().capitalize()
            if (occupancy != 1 and not (_accepted_occupancy and 0 < occupancy <= 1) and not (profile is not None and occupancy==0)) or not all(math.isfinite(v) for v in (*xyz,occupancy)):
                refuse('RECEPTOR_COORDINATES', 'Resolve partial/zero occupancy and nonfinite coordinates')
            if serial in serials:
                refuse('RECEPTOR_DUPLICATE', 'Duplicate atom serial')
            serials.add(serial)
            if residue not in SIDECHAINS:
                refuse('RECEPTOR_RESIDUE', f'Unsupported residue {residue}; provide reviewed standard protein')
            if chain not in seen_chains:
                seen_chains.append(chain)
            resid = f'{chain}:{number}{insertion}'
            if resid in residues and residues[resid][0] != residue:
                refuse('RECEPTOR_DUPLICATE', 'Conflicting residue identifier')
            residues.setdefault(resid, (residue, set()))[1].add(name)
            key = (chain, number, insertion, name)
            if key in keys:
                refuse('RECEPTOR_DUPLICATE', 'Duplicate residue atom')
            keys.add(key)
            if element == 'H':
                continue
            if element not in ('C','N','O','S') or not name.startswith(element):
                refuse('RECEPTOR_ELEMENT', 'Unsupported/mismatched protein atom element')
            atoms.append(ReceptorAtom(key, element, xyz, residue, occupancy))
        if not atoms or set(seen_chains) != set(chains) or set(templates) != set(residues):
            refuse('RECEPTOR_COVERAGE', 'Declared chains/templates must exactly cover supplied residues')
        by_chain = {c:[r for r in residues if r.startswith(c+':')] for c in chains}
        groups = list(by_chain.values()) if _reviewed_topology is None else _reviewed_topology
        if ([r for group in groups for r in group] != list(residues) or
            any(len({r.split(':')[0] for r in group}) != 1 for group in groups)):
            refuse('RECEPTOR_COVERAGE', 'Reviewed segments must preserve exact original residue order')
        for ids in groups:
            if len(ids) < 2:
                refuse('RECEPTOR_TERMINI', 'A single-residue chain needs a separately supported dual-terminal template')
            # Internal gaps cannot silently become new termini.
            sequence = [(int(r.split(':')[1].rstrip('ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz')), r) for r in ids]
            for (a, _), (b, _) in zip(sequence, sequence[1:]):
                if _reviewed_topology is None and b-a not in (0,1):
                    refuse('RECEPTOR_GAP', 'Resolve chain breaks/missing residues explicitly')
            for idx, resid in enumerate(ids):
                residue, _ = residues[resid]
                prefix = 'N' if idx == 0 else 'C' if idx == len(ids)-1 else ''
                allowed = {prefix + v for v in VARIANTS.get(residue, {residue})}
                if templates[resid] not in allowed:
                    refuse('RECEPTOR_TEMPLATE', f'Unsupported explicit template for {resid}')
                expected = {'N','CA','C','O', *SIDECHAINS[residue].split()}
                if prefix == 'C':
                    expected.add('OXT')
                actual = {a.key[3] for a in atoms if f'{a.key[0]}:{a.key[1]}{a.key[2]}' == resid}
                if actual != expected:
                    refuse('RECEPTOR_HEAVY_ATOMS', f'Missing/extra heavy atoms at {resid}; no automatic repair')
        paired = set()
        for pair in state['disulfides']:
            if (not isinstance(pair, list) or len(pair) != 2 or
                any(type(resid) is not str for resid in pair) or pair[0] == pair[1]):
                refuse('RECEPTOR_DISULFIDE', 'Declare disulfides as unique residue pairs')
            for resid in pair:
                if resid in paired or resid not in templates or not templates[resid].endswith('CYX'):
                    refuse('RECEPTOR_DISULFIDE', 'Disulfide declaration must match explicit CYX templates')
                paired.add(resid)
        if {r for r,t in templates.items() if t.endswith('CYX')} != paired:
            refuse('RECEPTOR_DISULFIDE', 'Unresolved CYX/disulfide state')
        connectivity = receptor_connectivity(lines, chains)
        if connectivity['stops']:
            first = connectivity['stops'][0]
            refuse('RECEPTOR_COMPONENT', first['reason'] + ' ' + first['next_action'])
        require_pairs(connectivity, state['disulfides'], stage='receptor')
        if paired:
            from .repair import RepairPolicy
            policy = RepairPolicy()
            coordinates = {(f'{a.key[0]}:{a.key[1]}{a.key[2]}', a.key[3]): a.xyz for a in atoms}
            for group in groups:
                for first, second in zip(group, group[1:]):
                    length = math.dist(coordinates[first, 'C'], coordinates[second, 'N'])
                    if not policy.peptide_CN_min_angstrom <= length <= policy.peptide_CN_max_angstrom:
                        refuse('RECEPTOR_DISULFIDE_PEPTIDE', f'{first} C / {second} N distance {length:.3f} Å violates reviewed peptide continuity')
            for line in lines:
                if not line.startswith('ATOM  ') or line[76:78].strip() not in ('H', 'D', 'T'):
                    continue
                name = line[12:16].strip()
                resid = f'{line[21]}:{line[22:27].strip()}'
                if resid in paired:
                    xyz = tuple(float(line[a:b]) for a,b in ((30,38),(38,46),(46,54)))
                    if name.lstrip('123').startswith(('HG', 'DG', 'TG')) or math.dist(xyz, coordinates[resid, 'SG']) < 1.55:
                        refuse('RECEPTOR_DISULFIDE_HYDROGEN', f'{resid} SG has a conflicting source hydrogen {name}')
        # Close unpaired sulfurs require review; never infer a disulfide state.
        sulfurs = [(f'{a.key[0]}:{a.key[1]}{a.key[2]}', a.xyz) for a in atoms if a.key[3]=='SG']
        declared_pairs = {frozenset(p) for p in state['disulfides']}
        sulfur_positions = dict(sulfurs)
        for first, second in state['disulfides']:
            distance = math.dist(sulfur_positions[first], sulfur_positions[second])
            if not DISULFIDE_MIN_ANGSTROM <= distance <= DISULFIDE_MAX_ANGSTROM:
                refuse('RECEPTOR_DISULFIDE_GEOMETRY',
                       f'Declared SG pair {first}/{second} is {distance:.3f} A apart; '
                       'review contradictory coordinates (sanity interval 1.5..2.5 A, inclusive)')
        for i,(r,xyz) in enumerate(sulfurs):
            for s,other in sulfurs[i+1:]:
                if sum((a-b)**2 for a,b in zip(xyz,other)) <= DISULFIDE_MAX_ANGSTROM**2 and frozenset((r,s)) not in declared_pairs:
                    refuse('RECEPTOR_DISULFIDE', 'Close sulfurs lack an explicit disulfide declaration')
        return ReceptorRecord(tuple(atoms), dict(templates), tuple(chains),
                              tuple(tuple(ids) for ids in groups) if _reviewed_topology is not None or paired else (),
                              unobserved_inventory(data,profile),
                              tuple(sorted(tuple(sorted(p)) for p in declared_pairs)))
    except PreparationError:
        raise
    except (ValueError, TypeError, KeyError, UnicodeError) as exc:
        refuse('RECEPTOR_PARSE', f'Malformed selected standard-protein PDB/state: {exc}')
