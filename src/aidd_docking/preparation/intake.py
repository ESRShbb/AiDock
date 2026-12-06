"""Bounded PDB selection and authority-to-original-coordinate reference intake.

Selection is bytes/geometry only. Chemical mapping is lazy, never preparation,
embedding, fitting, charge assignment or a topology guessed from distances.
"""
from __future__ import annotations

from collections import Counter
import math
import re

from aidd_docking.core.digests import sha256_bytes
from .contracts import PreparationError
from ._pdb_element import pdb_element
from .connectivity import classify_connectivity, selected_ssbond_records, heterogen_classes, ION_COMPONENTS, _serials

MAX_MATCHES = 4096
MAX_SEARCH_NODES = 1000000


def refuse(code, message):
    raise PreparationError(code, message, stage='intake')


def _instance(value):
    if (type(value) is not dict or set(value)!={'chain','number','insertion','name'} or
        any(type(v) is not str for v in value.values()) or
        not re.fullmatch('[A-Za-z0-9 ]',value['chain']) or
        not re.fullmatch(r'-?\d+',value['number']) or
        not re.fullmatch('[A-Za-z]?',value['insertion']) or
        not re.fullmatch('[A-Za-z0-9]{1,3}',value['name'])):
        refuse('INTAKE_SELECTOR','Use exact chain/number/insertion/name strings, never a first-match selector')
    return tuple(value[k] for k in ('chain','number','insertion','name'))


def _atom(line):
    try:
        if len(line.rstrip('\r\n'))<78:raise ValueError('Complete coordinate/element columns required')
        xyz=tuple(float(line[a:b]) for a,b in ((30,38),(38,46),(46,54)))
        occupancy=float(line[54:60]);serial=int(line[6:11])
        if serial<=0 or not all(math.isfinite(v) for v in (*xyz,occupancy)) or not 0<=occupancy<=1:
            raise ValueError('Finite coordinates and occupancy in0..1 required')
        value={'chain':line[21],'number':line[22:26].strip(),'insertion':line[26].strip(),'name':line[17:20].strip()}
        key=_instance(value)
        element=pdb_element(line[76:78])
        return {'instance':key,'serial':serial,'name':line[12:16].strip(),'altloc':line[16].strip(),
                'element':element,'xyz':xyz,'occupancy':occupancy,'line':line}
    except (ValueError,IndexError) as exc:refuse('INTAKE_PDB',str(exc))


def _conect_serials(line):
    try:
        return _serials(line)
    except ValueError as exc:
        refuse('INTAKE_CONNECTIVITY', str(exc))


def scan_model(data, model):
    try:lines=data.decode('ascii').splitlines(keepends=True)
    except (AttributeError,UnicodeError):refuse('INTAKE_PDB','Supply exact ASCII PDB bytes')
    has_models=any(l.startswith('MODEL ') for l in lines);active=None;seen=set();selected=[];atoms=[]
    for line in lines:
        if line.startswith('MODEL '):
            try:number=int(line[10:14])
            except ValueError:refuse('INTAKE_MODEL','MODEL requires an integer serial')
            if active is not None or number in seen:refuse('INTAKE_MODEL','Nested or repeated MODEL serial')
            seen.add(number);active=number;continue
        if line.startswith('ENDMDL'):
            if active is None:refuse('INTAKE_MODEL','Unmatched ENDMDL')
            active=None;continue
        if line.startswith(('ATOM  ','HETATM')):
            if has_models and active is None:refuse('INTAKE_MODEL','Atoms outside MODEL boundaries')
            if (active if has_models else 1)==model:
                atom=_atom(line);atoms.append(atom);selected.append(line)
        elif line.startswith('TER') and (active if has_models else 1)==model:selected.append(line)
    if active is not None or (model not in seen if has_models else model!=1):refuse('INTAKE_MODEL','Requested model absent or unterminated')
    if len({a['serial'] for a in atoms})!=len(atoms):refuse('INTAKE_PDB','Duplicate serials in selected model')
    return lines, atoms, selected


def select_complex(data, selector):
    """Select one explicit model/chains/reference, retaining source protein bytes."""
    fields={'model','chains','reference','reference_altloc','dry_receptor','exclude_residues'}
    if type(selector) is not dict or set(selector)!=fields:
        refuse('INTAKE_SELECTOR','Declare model, chains, reference, reference_altloc, dry_receptor and exclude_residues')
    chains=selector['chains'];model=selector['model'];alt=selector['reference_altloc']
    if (type(model) is not int or model<1 or type(chains) is not list or not chains or
        any(type(c) is not str or not re.fullmatch('[A-Za-z0-9]',c) for c in chains) or len(set(chains))!=len(chains) or
        type(alt) is not str or not re.fullmatch('[A-Za-z]?',alt) or selector['dry_receptor'] is not True):
        refuse('INTAKE_SELECTOR','Explicit positive model, unique chains, one reference altloc (blank allowed), and dry_receptor=true required')
    reference=_instance(selector['reference']);exclusions={}
    if type(selector['exclude_residues']) is not list:refuse('INTAKE_SELECTOR','exclude_residues must be an explicit list')
    for item in selector['exclude_residues']:
        if type(item) is not dict or set(item)!={'instance','reason'} or type(item['reason']) is not str or not item['reason'].strip():
            refuse('INTAKE_SELECTOR','Each excluded nonwater instance requires an exact instance and reason')
        key=_instance(item['instance'])
        if key in exclusions or key==reference:refuse('INTAKE_SELECTOR','Duplicate/excluded reference selector')
        exclusions[key]=item['reason']
    lines, atoms, selected = scan_model(data, model)
    present={a['instance'] for a in atoms}
    if reference not in present or any(k not in present for k in exclusions):refuse('INTAKE_SELECTION_MISSING','Reference or explicit excluded instance absent in selected model')
    if any(c not in {a['instance'][0] for a in atoms if a['line'].startswith('ATOM  ')} for c in chains):
        refuse('INTAKE_SELECTION_MISSING','Every selected protein chain needs ATOM records')
    protein=[a for a in atoms if a['line'].startswith('ATOM  ') and a['instance'][0] in chains]
    if any(a['instance'] in exclusions or a['instance']==reference for a in protein):refuse('INTAKE_SELECTOR','Cannot exclude/select a protein ATOM instance as the small-molecule reference')
    component_classes = heterogen_classes(atoms)
    if component_classes.get(reference) in ION_COMPONENTS:
        refuse('INTAKE_REFERENCE', 'An ion or metal component cannot be selected as the small-molecule reference.')
    ref_all=[a for a in atoms if a['instance']==reference]
    if alt and not any(a['altloc']==alt for a in ref_all):refuse('INTAKE_ALTLOC','Requested reference altloc absent')
    if not alt and any(a['altloc'] for a in ref_all):refuse('INTAKE_ALTLOC','Choose reference altloc explicitly; no first candidate')
    ref=[a for a in ref_all if a['altloc'] in ('',alt) and a['element'] not in ('H','D','T')]
    if not ref or len({a['name'] for a in ref})!=len(ref):refuse('INTAKE_REFERENCE','Reference must have unique selected heavy-atom names')
    if any(a['occupancy']!=1 for a in ref):refuse('INTAKE_REFERENCE','Reference coordinates require full occupancy; receptor unobserved policy does not authorize ligand geometry')
    connectivity, edges = classify_connectivity(lines, atoms, model, chains, reference=reference, ref=ref)
    if connectivity['stops']:
        first = connectivity['stops'][0]
        exc = PreparationError('INTAKE_CONNECTIVITY', first['reason'] + ' ' + first['next_action'], stage='intake')
        exc.evidence = connectivity
        raise exc
    retained_records = selected_ssbond_records(connectivity)
    protein_ids={a['serial'] for a in protein}
    counts=Counter()
    omitted={}
    for atom in atoms:
        key=atom['instance']
        if atom['serial'] in protein_ids:continue
        component = component_classes.get(key)
        if key==reference:reason='selected_reference_outside_receptor'
        elif component in ION_COMPONENTS:
            refuse('INTAKE_COMPONENT', f'{key} {atom["name"]} requires ion-specific scoring treatment. '
                   'Generic cosolvent exclusions and chain selection cannot authorize omitting an ion.')
        elif key[0] not in chains:reason='unselected_chain'
        elif component == 'water':reason='explicit_dry_water'
        elif component == 'glycan_component':
            refuse('INTAKE_COMPONENT', f'{key} {atom["name"]} requires glycan-specific scoring treatment. '
                   'Generic cosolvent exclusions cannot authorize a dry glycan omission.')
        elif key in exclusions:reason='explicit_nonwater_exclusion'
        else:refuse('INTAKE_COMPONENT','Unsupported retained-chain component '+str(key)+'; supply explicit noncovalent exclusion or supported chemistry, never delete implicitly')
        counts[reason+':'+key[3]]+=1
        if retained_records:
            item = omitted.setdefault(key, {'instance': list(key), 'reason': reason, 'atom_serials': []})
            item['atom_serials'].append(atom['serial'])
    # Missing-residue annotations and selected TER/SEQRES stay as evidence; no gap closure.
    context=[l for l in lines if l.startswith(('REMARK 465','REMARK 470')) or (l.startswith('SEQRES') and l[11:12] in chains)]
    body=[];last_selected=False
    for line in selected:
        if line.startswith('ATOM  '):
            last_selected=line[21] in chains
            if last_selected:body.append(line)
        elif line.startswith('TER') and last_selected:body.append(line);last_selected=False
    receptor=''.join(context+retained_records+body).encode('ascii')+b'END\n'
    reference_pdb=''.join(a['line'][:16]+' '+a['line'][17:] for a in ref).encode('ascii')+b'END\n'
    record={'schema_id':'aidd-complex-intake-v1','source_sha256':sha256_bytes(data),'selectors':selector,
            'receptor_sha256':sha256_bytes(receptor),'reference_pdb_sha256':sha256_bytes(reference_pdb),
            'protein_records':len(protein),'protein_heavy_atoms':sum(a['element'] not in ('H','D','T') for a in protein),
            'zero_occupancy_records':sum(a['occupancy']==0 for a in protein),
            'reference_heavy_atoms':len(ref),'exclusions':dict(sorted(counts.items())),
            'warnings':['Unselected-chain heterogens were omitted by the explicit chain selector; biochemical role/pocket effects not assessed']
                if any(a['line'].startswith('HETATM') and a['instance'][0] not in chains and a['instance']!=reference and a['instance'][3] not in ('HOH','WAT','DOD') for a in atoms) else [],
            'chemical_changes':[],'selection_changes':['explicit model/chains/dry receptor/reference selection; protein coordinates/occupancy/IDs unchanged',
                'reference alternate label cleared only after explicit selection; reference hydrogen records not used'],
            'chemical_mapping':'not_assessed_until_inputs','topology':'original CONECT only; no distance-derived bonds'}
    if connectivity['raw_records']:
        record['connectivity'] = connectivity
    if retained_records:
        record['scoring_selection'] = {
            'omitted_instances': list(omitted.values()),
            'present': 'All selected protein atom lines and identity-image disulfides are retained.',
            'atom_mapping': 'Original protein serials are unchanged during selection; see atom_mapping.json for PDBQT correspondence.',
            'site_mapping': 'Selected reference uses original coordinates; see intake mapping and site_frame in the preparation manifest.',
        }
    return receptor,reference_pdb,ref,edges,record


def _matches(elements, edges, atoms, target_edges):
    """Complete unweighted topology isomorphisms; bounded and deterministic."""
    n=len(elements)
    if n>256:refuse('INTAKE_MAPPING_LIMIT','Reference exceeds256 heavy atoms for bounded topology search')
    if n!=len(atoms):refuse('INTAKE_MAPPING','Authority/reference heavy counts differ')
    adj=[set() for _ in elements];other=[set() for _ in atoms];ordinal={a['serial']:i for i,a in enumerate(atoms)}
    for a,b in edges:adj[a].add(b);adj[b].add(a)
    for a,b in target_edges:other[ordinal[a]].add(ordinal[b]);other[ordinal[b]].add(ordinal[a])
    if sum(map(len,adj))!=sum(map(len,other)):refuse('INTAKE_MAPPING','Incomplete/nonmatching original CONECT topology; no distance fallback')
    choices=[[j for j,a in enumerate(atoms) if a['element']==el and len(other[j])==len(adj[i])] for i,el in enumerate(elements)]
    order=sorted(range(n),key=lambda i:(len(choices[i]),-len(adj[i]),i));found=[];current={};used=set();visited=0
    def visit(depth):
        nonlocal visited
        visited+=1
        if visited>MAX_SEARCH_NODES:refuse('INTAKE_MAPPING_LIMIT','Topology search node bound reached; supply an unambiguous authority/source')
        if depth==n:
            found.append(tuple(current[i] for i in range(n)))
            if len(found)>MAX_MATCHES:refuse('INTAKE_MAPPING_LIMIT','Complete mapping enumeration exceeds4096; no truncated acceptance')
            return
        i=order[depth]
        for j in choices[i]:
            if j in used or any((k in adj[i])!=(v in other[j]) for k,v in current.items()):continue
            current[i]=j;used.add(j);visit(depth+1);used.remove(j);del current[i]
    visit(0)
    if not found:refuse('INTAKE_MAPPING','No complete element/connectivity mapping')
    return sorted(found)


def map_reference(authority, atoms, edges):
    """Validate authority graph/stereo on original heavy coordinates; no H placement."""
    import io
    from .ligand import _chem, inspect_ligand
    from .sdf_format import normalize_sdf_format
    from .stereo import accurate_cip_copy, cip_metadata
    Chem=_chem();normalized,format_record=normalize_sdf_format(authority)
    if normalized.count(b'$$$$')!=1 or normalized.split(b'$$$$',1)[1].strip():refuse('INTAKE_AUTHORITY','Exactly one authority SDF record required')
    mols=list(Chem.ForwardSDMolSupplier(io.BytesIO(normalized),sanitize=True,removeHs=False,strictParsing=True))
    if len(mols)!=1 or mols[0] is None:refuse('INTAKE_AUTHORITY','Authority SDF cannot be read')
    source=mols[0]
    inspected=inspect_ligand(normalized,'sdf_3d_trusted' if source.GetConformer().Is3D() else 'sdf_2d')
    heavy_source=[a.GetIdx() for a in source.GetAtoms() if a.GetAtomicNum()!=1]
    mol=Chem.RemoveHs(Chem.Mol(inspected.molecule));mol=accurate_cip_copy(mol)
    def stereo(m):
        labeled=accurate_cip_copy(m)
        result={('atom',a.GetIdx()):a.GetProp('_CIPCode') for a in labeled.GetAtoms() if a.HasProp('_CIPCode')}
        for b in labeled.GetBonds():
            if str(b.GetStereo())!='STEREONONE':
                if not b.HasProp('_CIPCode') or b.GetProp('_CIPCode') not in ('E','Z'):refuse('INTAKE_STEREO','Unsupported/unresolved authority or coordinate bond stereo')
                result[('bond',b.GetIdx())]=b.GetProp('_CIPCode')
        return result
    expected=stereo(mol);authority_edges=[(b.GetBeginAtomIdx(),b.GetEndAtomIdx()) for b in mol.GetBonds()]
    candidates=_matches([a.GetSymbol() for a in mol.GetAtoms()],authority_edges,atoms,edges)
    ranks=list(Chem.CanonicalRankAtoms(mol,breakTies=False,includeChirality=True));valid=[]
    for match in candidates:
        observed=Chem.Mol(mol);observed.RemoveAllConformers();conf=Chem.Conformer(len(atoms));conf.Set3D(True)
        for i,j in enumerate(match):conf.SetAtomPosition(i,atoms[j]['xyz'])
        observed.AddConformer(conf);Chem.RemoveStereochemistry(observed)
        Chem.AssignStereochemistryFrom3D(observed,replaceExistingTags=True)
        Chem.AssignStereochemistry(observed,cleanIt=True,force=True)
        if stereo(observed)==expected:valid.append((match,observed))
    if not valid:refuse('INTAKE_STEREO','No coordinate-derived stereo agrees with authority; no copied-tag acceptance')
    signatures=[tuple(ranks[match.index(j)] for j in range(len(atoms))) for match,_ in valid]
    if any(s!=signatures[0] for s in signatures):refuse('INTAKE_MAP_NON_EQUIVALENT','Accepted mappings assign original atoms to different chemical symmetry classes')
    match,observed=min(valid,key=lambda v:tuple(atoms[j]['serial'] for j in v[0]))
    # Keep SDF heavy rows in original PDB order: geometry-only site sums retain
    # their exact order/center across preview PDB and chemically checked SDF.
    order=[match.index(j) for j in range(len(atoms))];output=Chem.RenumberAtoms(observed,order)
    sdf=(Chem.MolToMolBlock(output)+'\n$$$$\n').encode('ascii')
    checked=inspect_ligand(sdf,'sdf_3d_trusted')
    if checked.structural_key!=inspected.structural_key:refuse('INTAKE_IDENTITY','Mapped/written reference changed chemical state')
    if checked.coordinates!=tuple(a['xyz'] for a in atoms):refuse('INTAKE_COORDINATES','SDF serialization changed original heavy coordinates')
    mapping=[{'authority_index':heavy_source[i],'reference_index':match[i],'pdb_serial':atoms[match[i]]['serial'],
              'pdb_name':atoms[match[i]]['name'],'element':atoms[match[i]]['element'],'xyz':list(atoms[match[i]]['xyz'])} for i in range(len(match))]
    return sdf,{'authority_sha256':sha256_bytes(authority),'authority_normalization':format_record,
                'reference_sha256':sha256_bytes(sdf),'candidate_maps':len(candidates),'stereo_valid_maps':len(valid),
                'enumeration_complete':True,'mapping':mapping,'CIP':cip_metadata(),'output_stereo':checked.stereo,
                'source_chemical_key':inspected.structural_key,'reference_chemical_key':checked.structural_key,
                'equivalence':'authority chemical symmetry ranks with chirality; deterministic serial ordering',
                'changes':['authority heavy graph mapped to original PDB coordinates','explicit H records represented by authority heavy graph; no H coordinates generated'],
                'fit':False,'coordinate_generation':False}
