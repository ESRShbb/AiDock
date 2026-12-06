"""Read-only result consistency checks. Optional chemistry is loaded explicitly."""
from __future__ import annotations
import csv
import io
import math
from pathlib import Path
from aidd_docking.entry._io import EntryError, binding, encode, loads, plain_path, read_file, sha

FILES = frozenset(('poses.pdbqt','poses.sdf','scores.csv','qc.json','provenance.json','failures.json','README.md'))


def refuse(code, message):
    raise EntryError(code, message, stage='presentation')



def json_object(data, label):
    """Parse only after applicable byte bindings; never hide input as absence."""
    try:
        value=loads(data)
    except (ValueError, UnicodeError, RecursionError) as exc:
        raise EntryError('PRESENT_PARSE', label+' JSON cannot be parsed: '+str(exc)[:512],stage='presentation') from exc
    if type(value) is not dict:
        refuse('PRESENT_DATA', label+' JSON root must be an object')
    return value


def bound_record(record, label):
    """Validate just the hash/size fields needed before reading bound JSON."""
    if type(record) is not dict:
        refuse('PRESENT_DATA', label+' binding must be an object')
    digest=record.get('sha256');size=record.get('size_bytes')
    if type(digest) is not str or len(digest)!=64 or any(c not in '0123456789abcdef' for c in digest) or type(size) is not int or size<0:
        refuse('PRESENT_DATA', label+' binding requires SHA256 and nonnegative integer size')
    return record


def number(value, label):
    if isinstance(value, bool):
        refuse('PRESENT_DATA', label+' must be finite')
    try:
        result = float(value)
    except (ValueError, TypeError):
        refuse('PRESENT_DATA', label+' must be finite')
    if not math.isfinite(result):
        refuse('PRESENT_DATA', label+' must be finite')
    return result


def checked_projection(provenance, manifest, receptor_sha):
    """Validate projection intent independently of original-complex ownership."""
    from aidd_docking.preparation.contracts import digest
    from aidd_docking.preparation.projection import POLICY

    def fail():
        refuse('PRESENT_PROJECTION', 'Projection intent, scoring receptor and omission disclosure must match retained bindings')

    def object_field(parent, key):
        value = parent.get(key, {})
        if type(value) is not dict:
            fail()
        return value

    def inventory(rows, key):
        if type(rows) is not list or any(type(row) is not dict or type(row.get(key)) is not str for row in rows):
            fail()
        mapped = {row[key]: row for row in rows}
        if len(mapped) != len(rows):
            fail()
        return mapped

    request = object_field(manifest, 'request')
    preparation = object_field(object_field(request, 'site_intent'), 'preparation')
    decisions = object_field(manifest, 'site_preparation')
    outputs = inventory(manifest.get('outputs', []), 'kind')
    roles = inventory(provenance.get('inputs', []), 'role')
    requested = 'projection' in preparation
    projection = manifest.get('receptor_projection')
    projection_evidence = ('receptor_projection' in manifest or 'receptor_projection' in provenance or
                           'projection' in decisions or 'receptor_projection_map' in outputs or
                           'preparation:receptor_projection_map' in roles)
    connected = 'connectivity_selection' in request
    has_original = ('original_complex' in request or 'original_complex_pdb' in outputs or
                    'preparation:original_complex_pdb' in roles)
    if not requested and not connected:
        if projection_evidence or has_original or 'connectivity_selection' in manifest:
            fail()
        return None

    def binding_matches(kind, expected):
        output = outputs.get(kind, {})
        retained = roles.get('preparation:' + kind, {})
        return all(output.get(key) == retained.get(key) == expected.get(key) for key in ('sha256', 'size_bytes')) and (
            type(expected.get('sha256')) is str and len(expected['sha256']) == 64 and
            all(c in '0123456789abcdef' for c in expected['sha256']) and
            type(expected.get('size_bytes')) is int and expected['size_bytes'] >= 0)

    original = object_field(request, 'original_complex')
    request_digest = digest(request)
    if (not binding_matches('original_complex_pdb', original) or
            manifest.get('request_digest') != request_digest or provenance.get('request_digest') != request_digest):
        fail()
    if connected:
        selection = object_field(manifest, 'connectivity_selection')
        selectors = object_field(request, 'connectivity_selection')
        if (requested or projection_evidence or not preparation or not selectors or
                selection.get('selectors') != selectors or
                selection.get('schema_id') != 'aidd-complex-intake-v1' or
                selection.get('source_sha256') != original['sha256'] or
                selection.get('receptor_sha256') != object_field(request, 'receptor').get('sha256') or
                not binding_matches('receptor_source_pdb', request['receptor']) or
                type(selection.get('scoring_selection')) is not dict or
                type(manifest.get('receptor_disulfides')) is not dict or
                manifest['receptor_disulfides'] != provenance.get('receptor_disulfides')):
            fail()
        return None

    intent = object_field(preparation, 'projection')
    decision = object_field(decisions, 'projection')
    note = decision.get('note')
    linked = {'receptor_pdbqt': 'scoring_pdbqt_sha256', 'receptor_projection_map': 'map_sha256'}
    if ('connectivity_selection' in manifest or 'receptor_disulfides' in manifest or
        object_field(intent, 'option').get('policy') != POLICY or intent.get('source_sha256') != original['sha256'] or
        decision.get('policy') != POLICY or decision.get('review') != intent['option'] or
        decision.get('original_sha256') != original['sha256'] or decision.get('selectors') != intent.get('selector') or
        decision.get('selected_sha256') != object_field(request, 'receptor').get('sha256') or
        not binding_matches('receptor_source_pdb', request.get('receptor', {})) or
        type(projection) is not dict or
        set(projection) != {'policy', 'scoring_pdb_sha256', 'scoring_pdbqt_sha256', 'map_sha256', 'note'} or
        projection != provenance.get('receptor_projection') or projection['policy'] != POLICY or
        projection['scoring_pdb_sha256'] != receptor_sha or type(note) is not str or not note.strip() or
        projection['note'] != note or
        any(type(obj.get('warnings')) is not list or note not in obj['warnings'] for obj in (manifest, provenance)) or
        any(not binding_matches(kind, outputs.get(kind, {})) or projection[field] != outputs[kind]['sha256']
            for kind, field in linked.items())):
        fail()
    return projection


def checked_inputs(bundle, receptor, preparation_manifest=None):
    """Bind the derived PDB via retained preparation and coordinate checks.

    The complete historical preparation tree is not needed or reconstructed.
    Hash binding asserts consistency with retained claims, not authentication.
    """
    root = plain_path(str(bundle), Path.cwd())
    receptor = plain_path(str(receptor), Path.cwd())
    manifest = plain_path(str(preparation_manifest or receptor.with_name('preparation_manifest.json')), Path.cwd())
    if not root.is_dir() or {p.name for p in root.iterdir()} != FILES:
        refuse('PRESENT_BUNDLE', 'Expected the unchanged seven-file results directory')
    paths = {name: root/name for name in FILES}
    paths.update(receptor=receptor, preparation_manifest=manifest)
    records = {name:binding(path, name) for name,path in paths.items()}
    raw = {name:read_file(path) for name,path in paths.items()}
    # A second read is verified too; later pre-publication recheck covers inputs.
    if any(sha(raw[k]) != v['sha256'] for k,v in records.items()):
        refuse('PRESENT_INPUT_CHANGED','Input changed while snapshotting')
    # Provenance supplies the bindings; parse it alone. All other JSON bytes
    # must pass those bindings before their contents reach a parser.
    p=json_object(raw['provenance.json'],'provenance.json')
    for key in ('case_id','job_id','schema_id'):
        if type(p.get(key)) is not str or not 0<len(p[key])<=512:
            refuse('PRESENT_DATA','Bounded nonempty result identity required: '+key)
    outputs = p.get('outputs',[])
    if type(outputs) is not list or any(type(r) is not dict or type(r.get('relative_path')) is not str for r in outputs):
        refuse('PRESENT_DATA','provenance.json outputs must be named binding objects')
    if len(outputs)!=6 or {r.get('relative_path') for r in outputs} != FILES-{'provenance.json'}:
        refuse('PRESENT_INTEGRITY','Retained output inventory must name all six other result files')
    for r in outputs:
        bound_record(r,'provenance.json output '+r['relative_path'])
        b=raw[r['relative_path']]
        if sha(b)!=r.get('sha256') or len(b)!=r.get('size_bytes'):
            refuse('PRESENT_INTEGRITY','Result hash/size mismatch: '+r['relative_path'])
    pref=bound_record(p.get('preparation_manifest_reference'),'preparation_manifest_reference')
    if sha(raw['preparation_manifest'])!=pref.get('sha256') or len(raw['preparation_manifest'])!=pref.get('size_bytes'):
        refuse('PRESENT_INTEGRITY','Preparation manifest differs from retained result reference')
    q=json_object(raw['qc.json'],'qc.json')
    m=json_object(raw['preparation_manifest'],'preparation_manifest.json')
    if type(q.get('poses')) is not list or any(type(pose) is not dict or type(pose.get('checks')) is not dict or type(pose.get('rmsd')) is not dict for pose in q['poses']):
        refuse('PRESENT_DATA','qc.json poses require object checks and rmsd metadata')
    for pose in q['poses']:
        if any(type(pose['checks'].get(k)) is not dict for k in ('identity','stereo','bond_lengths','box','receptor_contact')):
            refuse('PRESENT_DATA','qc.json check metadata must be objects')
    if type(m.get('request')) is not dict or type(m.get('coordinate_checks')) is not dict or type(m.get('outputs')) is not list or any(type(r) is not dict for r in m['outputs']):
        refuse('PRESENT_DATA','preparation_manifest.json requires object request/coordinate_checks and object-array outputs')
    digest=m.get('self_digest'); unsigned={k:v for k,v in m.items() if k!='self_digest'}
    # Preparation uses core canonical JSON, not the pretty entry encoder.
    from aidd_docking.core.digests import canonical_json
    if sha(canonical_json(unsigned).encode())!=digest:
        refuse('PRESENT_INTEGRITY','Preparation self digest differs (consistency check, not authentication)')
    if any(m.get('request',{}).get(k)!=p[k] for k in ('case_id','job_id')):
        refuse('PRESENT_INTEGRITY','Result/preparation case/job identities differ')
    inputs=p.get('inputs',[])
    if type(inputs) is not list or any(type(r) is not dict or type(r.get('role')) is not str for r in inputs):
        refuse('PRESENT_DATA','provenance.json inputs must be named role objects')
    role={r['role']:r for r in inputs}
    if len(role)!=len(p.get('inputs',[])):refuse('PRESENT_INTEGRITY','Duplicate retained input roles')
    derived=role.get('preparation:receptor_derived_pdb',{})
    if derived.get('sha256')!=sha(raw['receptor']) or derived.get('size_bytes')!=len(raw['receptor']):
        refuse('PRESENT_RECEPTOR','Receptor must be the exact derived PDB bound to these results')
    # Bind the derived PDB to the actual docked receptor, not just spatial proximity.
    receptor_qt=role.get('preparation:receptor_pdbqt',{})
    mout={r['kind']:r for r in m.get('outputs',[])}
    if any(mout.get(kind,{}).get('sha256')!=ref.get('sha256') or not ref.get('sha256')
           for kind,ref in (('receptor_derived_pdb',derived),('receptor_pdbqt',receptor_qt))):
        refuse('PRESENT_FRAME','Preparation/results receptor bindings disagree')
    projection = checked_projection(p, m, derived['sha256'])
    delta=m.get('coordinate_checks',{}).get('receptor_pdbqt_max_axis_error')
    if type(delta) not in (int,float) or not math.isfinite(delta) or not 0<=delta<=0.001:
        refuse('PRESENT_FRAME','Missing/invalid retained derived-PDB to docked-PDBQT coordinate check')
    n=p.get('pose_count')
    if type(n) is not int or not 1<=n<=20 or type(q.get('pose_count')) is not int or q.get('pose_count')!=n or len(q.get('poses',[]))!=n:
        refuse('PRESENT_POSES','Expected consistent1..20 retained poses')
    from aidd_docking.preparation.repair import _parse
    _,residues,atoms,_,_=_parse(raw['receptor'])
    if len(atoms)>20000 or any(a['altloc'] for a in atoms):
        refuse('PRESENT_RECEPTOR','Receptor limit20000 atoms; unresolved altlocs not supported')
    poses=read_poses(raw,p,q,n)
    ligand_points=[a['xyz'] for pose in poses for a in pose['atoms'] if a['element']!='H']
    # Grid cells avoid receptor x pose-atom quadratic work for the display crop.
    cells={}
    for xyz in ligand_points:
        key=tuple(math.floor(x/6) for x in xyz); cells.setdefault(key,[]).append(xyz)
    selected=set()
    from itertools import product
    offsets=tuple(product((-1,0,1), repeat=3))
    for a in atoms:
        if a['element'] in ('H','D'): continue
        key=tuple(math.floor(x/6) for x in a['xyz'])
        if any(math.dist(a['xyz'],b)<=6 for d in offsets for b in cells.get(tuple(x+y for x,y in zip(key,d)),())):
            selected.add(a['resid'])
    pocket=[a for a in atoms if a['resid'] in selected]
    if len(selected)>600:
        refuse('PRESENT_LIMIT','Display/interaction pocket exceeds600 residues')
    return dict(root=root,raw=raw,records=records,provenance=p,qc=q,manifest=m,poses=poses,
                atoms=atoms,residues=residues,pocket=pocket,pocket_residues=sorted(selected),projection=projection)


def read_poses(raw,p,q,n):
    try:
        from rdkit import Chem
    except ImportError as exc:
        raise EntryError('PRESENT_DEPENDENCY','RDKit is required for explicit SDF graph parsing; no install attempted',stage='presentation') from exc
    blocks=[]; current=[]
    for line in raw['poses.sdf'].splitlines(keepends=True):
        current.append(line)
        if line.strip()==b'$$$$':
            blocks.append(b''.join(current));current=[]
    if len(blocks)!=n or b''.join(current).strip():
        refuse('PRESENT_PARSE','Invalid SDF record termination/count')
    mols=list(Chem.ForwardSDMolSupplier(io.BytesIO(raw['poses.sdf']),removeHs=False,sanitize=True,strictParsing=True))
    if len(mols)!=n or any(m is None for m in mols):
        refuse('PRESENT_PARSE','Invalid SDF or pose count; no repaired/guessed graph fallback')
    rows=list(csv.DictReader(io.StringIO(raw['scores.csv'].decode('utf-8'))))
    if len(rows)!=n: refuse('PRESENT_POSES','Score/pose count differs')
    import re
    models=re.findall(rb'(?m)^MODEL\s+(\d+)\s*\n(.*?)^ENDMDL\s*$',raw['poses.pdbqt'],re.S|re.M)
    if len(models)!=n: refuse('PRESENT_POSES','PDBQT MODEL count differs')
    from aidd_docking.preparation.meeko_adapter import parse_pdbqt
    poses=[]; graph=None
    mapping=p.get('atom_mapping',{}).get('authoritative_to_pdbqt')
    if not isinstance(mapping,list) or not mapping: refuse('PRESENT_MAPPING','Missing retained authoritative mapping')
    for r in mapping:
        if type(r) is not dict or set(r)!={'authoritative_index','pdbqt_serial'} or type(r['authoritative_index']) is not int or r['authoritative_index']<0 or (r['pdbqt_serial'] is not None and (type(r['pdbqt_serial']) is not int or r['pdbqt_serial']<=0)):
            refuse('PRESENT_MAPPING','Map indices/serials must be actual integers, never bool/float/string')
    for rank,(mol,block,row,model,qpose) in enumerate(zip(mols,blocks,rows,models,q['poses']),1):
        if not 1<=mol.GetNumAtoms()<=512 or not mol.GetNumHeavyAtoms() or mol.GetNumConformers()!=1:
            refuse('PRESENT_LIMIT','Each pose needs one retained conformer and <=512 atoms')
        if int(row['rank'])!=rank or type(qpose.get('rank')) is not int or qpose.get('rank')!=rank or int(model[0])!=rank or mol.GetProp('rank')!=str(rank):
            refuse('PRESENT_POSES','Pose rank/order differs across retained files')
        score=number(row['vina_affinity_kcal_mol'],'score')
        if abs(score-number(mol.GetProp('vina_affinity_kcal_mol'),'SDF score'))>1e-9:
            refuse('PRESENT_POSES','SDF/CSV score differs')
        vina=re.search(rb'REMARK VINA RESULT:\s+(\S+)',model[1])
        if vina is None or abs(score-number(vina[1],'PDBQT score'))>1e-6:
            refuse('PRESENT_POSES','PDBQT/CSV score differs')
        authority={r['role']:r for r in p.get('inputs',[])}.get('preparation:ligand_authoritative',{}).get('sha256')
        if not isinstance(authority,str) or len(authority)!=64 or any(c not in '0123456789abcdef' for c in authority) or mol.GetProp('authoritative_sha256')!=authority:
            refuse('PRESENT_MAPPING','Retained exported graph authority claim differs from original input record')
        if encode(loads(mol.GetProp('authoritative_to_pdbqt')))!=encode(mapping):
            refuse('PRESENT_MAPPING','SDF/provenance mapping differs')
        if loads(mol.GetProp('result_qc'))!=qpose['checks'] or loads(mol.GetProp('reference_rmsd'))!=qpose.get('rmsd'):
            refuse('PRESENT_POSES','SDF/JSON QC differs')
        if row['pose_status']!=qpose['status'] or any(row[k]!=qpose['checks'][k]['status'] for k in ('identity','stereo','bond_lengths','box','receptor_contact')):
            refuse('PRESENT_POSES','CSV/JSON QC differs')
        rmsd=qpose.get('rmsd',{}); rv=None
        if row['rmsd_status']!=rmsd.get('status'):refuse('PRESENT_POSES','RMSD status differs')
        if rmsd.get('status')=='pass':
            frame=p.get('common_frame',{})
            receptor_qt={r['role']:r for r in p.get('inputs',[])}.get('preparation:receptor_pdbqt',{})
            if frame.get('status')!='pass' or rmsd.get('frame')!=frame or frame.get('declaration',{}).get('receptor_sha256')!=receptor_qt.get('sha256'):
                refuse('PRESENT_FRAME','Assessed RMSD lacks consistent retained receptor/common-frame evidence')
            rv=number(rmsd.get('value_angstrom'),'RMSD')
            if rv<0 or abs(rv-number(row['rmsd_angstrom'],'CSV RMSD'))>1e-9:
                refuse('PRESENT_POSES','RMSD values differ')
        elif row['rmsd_angstrom']!='not_assessed':refuse('PRESENT_POSES','Unassessed RMSD requires the retained CSV not_assessed marker')
        conf=mol.GetConformer(); atoms=[]
        for atom in mol.GetAtoms():
            xyz=list(conf.GetAtomPosition(atom.GetIdx()))
            if not all(math.isfinite(x) for x in xyz): refuse('PRESENT_PARSE','Nonfinite SDF coordinate')
            atoms.append({'index':atom.GetIdx(),'element':atom.GetSymbol(),'xyz':xyz,'formal_charge':atom.GetFormalCharge(),'isotope':atom.GetIsotope()})
        bonds=[{'a':b.GetBeginAtomIdx(),'b':b.GetEndAtomIdx(),'order':b.GetBondTypeAsDouble()} for b in mol.GetBonds()]
        signature=([(a['element'],a['formal_charge'],a['isotope']) for a in atoms],bonds)
        if graph is not None and signature!=graph: refuse('PRESENT_MAPPING','Retained pose graphs differ')
        graph=signature
        qt=parse_pdbqt(model[1].decode('ascii'),ligand=True)
        # parse_pdbqt returns immutable atom records; only retained maps are used.
        by_serial=qt
        indices=[r['authoritative_index'] for r in mapping]; serials=[r['pdbqt_serial'] for r in mapping if r['pdbqt_serial'] is not None]
        if sorted(indices)!=list(range(len(atoms))) or len(set(serials))!=len(serials) or set(serials)!=set(by_serial):
            refuse('PRESENT_MAPPING','Retained map is not complete and unique')
        for r in mapping:
            a=atoms[r['authoritative_index']]; serial=r['pdbqt_serial']
            if serial is None:
                if a['element']!='H':refuse('PRESENT_MAPPING','Unmapped heavy atom')
            elif a['element']!=by_serial[serial].element:
                refuse('PRESENT_MAPPING','Retained mapped elements differ')
            elif max(abs(x-y) for x,y in zip(a['xyz'],by_serial[serial].xyz))>0.001+1e-9:
                refuse('PRESENT_MAPPING','Retained mapped coordinates differ')
        poses.append(dict(id=sha(raw['provenance.json'])[:12]+f'-pose-{rank:04d}',rank=rank,score=score,rmsd=rv,
                          rmsd_status=rmsd.get('status'),qc=qpose,atoms=atoms,bonds=bonds,mapping=mapping,
                          sdf=block,mol=mol))
    return poses
