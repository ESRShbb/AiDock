"""Private retained-presentation readers; no rendering or preparation at import."""
import io
import math
import re
from pathlib import Path
from aidd_docking.entry._io import read_file,plain_path,sha,loads
from ._inputs import refuse,json_object,bound_record,checked_projection


def select_pose(data,selector):
    if type(selector) is not dict or len(selector)!=1 or not set(selector)<={'pose_id','rank'}:refuse('PRESENT_PYMOL_SELECTOR','Use exactly pose_id or rank')
    field,value=next(iter(selector.items()))
    if (field=='rank' and (type(value) is not int or value<1)) or (field=='pose_id' and (type(value) is not str or not value or len(value)>512)):refuse('PRESENT_PYMOL_SELECTOR','Invalid literal selector')
    poses=data.get('poses')
    if type(poses) is not list or not poses or len(poses)>20 or any(type(p) is not dict for p in poses):refuse('PRESENT_PYMOL_DATA','Invalid pose inventory')
    record_field={'pose_id':'id','rank':'rank'}[field]
    found=[p for p in poses if p.get(record_field)==value and type(p.get(record_field)) is type(value)]
    if len(found)!=1:refuse('PRESENT_PYMOL_SELECTOR','Pose missing or ambiguous')
    if sum(p.get('id')==found[0].get('id') for p in poses)!=1 or sum(p.get('rank')==found[0].get('rank') for p in poses)!=1:refuse('PRESENT_PYMOL_SELECTOR','Selected pose ID/rank has conflicting duplicates')
    return found[0]


def facts(pose,atoms,residues,amap):
    from ._structure import _semantic_digest
    ligand=pose.get('atoms');bonds=pose.get('bonds');mapping=amap.get('pose_maps',{}).get(pose.get('id'))
    if type(ligand) is not list or not 1<=len(ligand)<=512 or any(type(a) is not dict or type(a.get('index')) is not int or a['index']!=i or type(a.get('xyz')) is not list or len(a['xyz'])!=3 or any(type(x) not in (int,float) or not math.isfinite(x) for x in a['xyz']) for i,a in enumerate(ligand)):refuse('PRESENT_PYMOL_MAPPING','Invalid indexed ligand coordinates')
    if type(bonds) is not list or len(bonds)>1024 or any(type(b) is not dict or any(type(b.get(k)) is not int or not 0<=b[k]<len(ligand) for k in ('a','b')) or b['a']==b['b'] or b.get('order') not in (1,1.5,2,3) or isinstance(b.get('order'),bool) for b in bonds):refuse('PRESENT_PYMOL_MAPPING','Unsupported literal ligand graph')
    if type(mapping) is not list or any(type(m) is not dict or type(m.get('authoritative_index')) is not int or (m.get('pdbqt_serial') is not None and type(m['pdbqt_serial']) is not int) for m in mapping) or sorted(m['authoritative_index'] for m in mapping)!=list(range(len(ligand))) or _semantic_digest(mapping)!=_semantic_digest(pose.get('mapping')):refuse('PRESENT_PYMOL_MAPPING','Incomplete or contradictory ligand map')
    score=pose.get('score')
    if score is not None and (type(score) not in (int,float) or not math.isfinite(score)):refuse('PRESENT_PYMOL_DATA','Score is not a finite number/null')
    interaction=pose.get('interaction');metrics=interaction.get('metrics') if type(interaction) is dict else None
    events_present=type(metrics) is dict and 'events' in metrics;events=metrics.get('events') if events_present else []
    if type(events) is not list or len(events)>20000:refuse('PRESENT_PYMOL_MAPPING','Events must be bounded array when present')
    by_label={r['residue']:r for r in residues.values()};by_serial={a['serial']:a for a in atoms};keys=[]
    for e in events:
        if type(e) is not dict:refuse('PRESENT_PYMOL_MAPPING','Malformed event')
        if any(type(e.get(k)) is not str for k in ('residue','chain','insertion','resname')):refuse('PRESENT_PYMOL_MAPPING','Event identity fields must be strings')
        r=by_label.get(e.get('residue'));serials=e.get('protein_atom_serials');names=e.get('protein_atom_names');indices=e.get('ligand_atom_indices')
        if r is None or type(e.get('number')) is not int or [e.get(k) for k in ('chain','number','insertion','resname')]!=[r[k] for k in ('chain','number','insertion','resname')]:refuse('PRESENT_PYMOL_MAPPING','Contradictory event source identity')
        if type(serials) is not list or not serials or any(type(s) is not int for s in serials) or len(serials)!=len(set(serials)) or type(names) is not list or any(type(n) is not str for n in names) or len(names)!=len(serials):refuse('PRESENT_PYMOL_MAPPING','Incomplete event serials/names')
        for serial,name in zip(serials,names):
            a=by_serial.get(serial) if type(serial) is int else None
            if a is None or a['residue_key']!=r['key'] or a['name']!=name:refuse('PRESENT_PYMOL_MAPPING','Wrong event atom serial/name')
        if type(indices) is not list or not indices or any(type(i) is not int or not 0<=i<len(ligand) for i in indices) or len(indices)!=len(set(indices)):refuse('PRESENT_PYMOL_MAPPING','Wrong ligand event indices')
        if e.get('type') not in metrics.get('assessed_types',[]):refuse('PRESENT_PYMOL_MAPPING','Event in unassessed class')
        keys.append(r['key'])
    return {'events':events,'events_present':events_present,'event_count':len(events) if events_present else None,
            'interaction':interaction,'key_residue_keys':list(dict.fromkeys(keys)),'event_residue_keys':keys}


def checked_ligand(raw,pose):
    from ._structure import _semantic_digest
    try:from rdkit import Chem
    except ImportError:refuse('PRESENT_PYMOL_DEPENDENCY','Optional retained SDF reader unavailable')
    mols=list(Chem.ForwardSDMolSupplier(io.BytesIO(raw),removeHs=False,sanitize=True,strictParsing=True))
    if len(mols)!=1 or mols[0] is None or mols[0].GetNumConformers()!=1:refuse('PRESENT_PYMOL_MAPPING','Need one literal retained SDF record')
    mol=mols[0];conf=mol.GetConformer()
    atoms=[{'index':a.GetIdx(),'element':a.GetSymbol(),'formal_charge':a.GetFormalCharge(),'isotope':a.GetIsotope(),'xyz':list(conf.GetAtomPosition(a.GetIdx()))} for a in mol.GetAtoms()]
    bonds=[{'a':b.GetBeginAtomIdx(),'b':b.GetEndAtomIdx(),'order':b.GetBondTypeAsDouble()} for b in mol.GetBonds()]
    if _semantic_digest(atoms)!=_semantic_digest(pose['atoms']) or _semantic_digest(bonds)!=_semantic_digest(pose['bonds']):refuse('PRESENT_PYMOL_MAPPING','SDF atoms/XYZ/state/graph differ from selected source')
    if any(a['isotope']!=0 for a in atoms):refuse('PRESENT_PYMOL_MAPPING','Isotope visualization not supported by this adapter')
    if mol.HasProp('rank') and mol.GetProp('rank')!=str(pose['rank']):refuse('PRESENT_PYMOL_MAPPING','SDF rank differs')
    if pose.get('score') is not None and mol.HasProp('vina_affinity_kcal_mol'):
        try:value=float(mol.GetProp('vina_affinity_kcal_mol'))
        except ValueError:refuse('PRESENT_PYMOL_MAPPING','Invalid retained SDF score')
        if value!=pose['score']:refuse('PRESENT_PYMOL_MAPPING','SDF score differs')
    lines=raw.decode().splitlines()
    if len(lines)<4 or 'V2000' not in lines[3] or sum(s=='$$$$' for s in lines)!=1:refuse('PRESENT_PYMOL_MAPPING','One V2000 record required; no normalization')
    na,nb=int(lines[3][:3]),int(lines[3][3:6]);edges=[{'a':int(s[:3])-1,'b':int(s[3:6])-1,'order':int(s[6:9])} for s in lines[4+na:4+na+nb]]
    if na!=len(atoms) or len(edges)!=nb or len({tuple(sorted((b['a'],b['b']))) for b in edges})!=nb or any(b['order'] not in (1,2,3,4) or not 0<=b['a']<na or not 0<=b['b']<na for b in edges):refuse('PRESENT_PYMOL_MAPPING','Invalid MOL bond encoding')
    return edges


def build_packet(bundle,selector):
    from ._structure import _source,_declared_graph,_fragments,_display_edges,_semantic_digest
    root=plain_path(str(bundle),Path.cwd());manifest_raw=read_file(root/'manifest.json');manifest=json_object(manifest_raw,'presentation manifest')
    if manifest.get('schema_id')!='aidd-presentation-manifest-v1' or type(manifest.get('outputs')) is not dict:refuse('PRESENT_PYMOL_INTEGRITY','Retained presentation manifest required')
    raw={};bindings={}
    def bound(name,record):
        record=bound_record(record,name);path=plain_path(str(root/name),root);b=read_file(path)
        if sha(b)!=record['sha256'] or len(b)!=record['size_bytes']:refuse('PRESENT_PYMOL_INTEGRITY','Bound bytes differ: '+name)
        bindings[str(path)]={'sha256':sha(b),'size_bytes':len(b)};return b
    bindings[str(root/'manifest.json')]={'sha256':sha(manifest_raw),'size_bytes':len(manifest_raw)}
    for name in ('data.json','receptor.pdb','atom_map.json','preparation_manifest.json','source_provenance.json','interactions.json'):
        raw[name]=bound(name,manifest['outputs'].get(name))
    data=json_object(raw['data.json'],'retained data')
    if data.get('schema_id')!='aidd-presentation-v1':refuse('PRESENT_PYMOL_DATA','Unsupported retained presentation payload')
    pose=select_pose(data,selector);pid=pose.get('id')
    if type(pid) is not str or not re.fullmatch(r'[0-9a-f]{12}-pose-[0-9]{4}',pid) or type(pose.get('rank')) is not int or pose['rank']<1:refuse('PRESENT_PYMOL_SELECTOR','Unsupported canonical pose identity')
    provenance=json_object(raw['source_provenance.json'],'source provenance')
    if any(k not in data or k not in provenance or data[k]!=provenance[k] for k in ('case_id','job_id')):refuse('PRESENT_PYMOL_INTEGRITY','Case/job source identity differs')
    if data.get('source_result_digest')!=sha(raw['source_provenance.json']) or not pid.startswith(data['source_result_digest'][:12]+'-pose-') or pid!=data['source_result_digest'][:12]+f'-pose-{pose["rank"]:04d}':refuse('PRESENT_PYMOL_INTEGRITY','Pose/source/rank identity differs')
    if pid not in manifest.get('pose_ids',[]):refuse('PRESENT_PYMOL_INTEGRITY','Pose absent from manifest')
    review_name='review/'+pid+'/bundle.json';review_raw=read_file(plain_path(str(root/review_name),root));review=json_object(review_raw,'review bundle')
    from aidd_docking.review.bundle import verify_bundle
    verify_bundle(review,root)
    bindings[str(root/review_name)]={'sha256':sha(review_raw),'size_bytes':len(review_raw)}
    if review.get('pose_id')!=pid or review.get('source_result_digest')!=data['source_result_digest']:refuse('PRESENT_PYMOL_INTEGRITY','Selected review bundle identity differs')
    name='review/'+pid+'/one_pose.sdf';artifacts=review.get('artifacts')
    if type(artifacts) is not list:refuse('PRESENT_PYMOL_INTEGRITY','Review artifacts missing')
    candidates=[a for a in artifacts if type(a) is dict and a.get('kind')=='one_pose_sdf' and a.get('relative_path')==name]
    if len(candidates)!=1:refuse('PRESENT_PYMOL_INTEGRITY','One unambiguous retained one-pose SDF required')
    ligand=bound(name,candidates[0]);amap=json_object(raw['atom_map.json'],'atom map');prep=json_object(raw['preparation_manifest.json'],'preparation manifest')
    from aidd_docking.core.digests import canonical_json
    if prep.get('self_digest')!=sha(canonical_json({k:v for k,v in prep.items() if k!='self_digest'}).encode()):refuse('PRESENT_PYMOL_INTEGRITY','Preparation consistency digest differs; not authentication')
    pref=bound_record(provenance.get('preparation_manifest_reference'),'preparation reference')
    if pref['sha256']!=sha(raw['preparation_manifest.json']) or pref['size_bytes']!=len(raw['preparation_manifest.json']):refuse('PRESENT_PYMOL_INTEGRITY','Preparation binding differs')
    source_inputs=provenance.get('inputs',[])
    if not any(type(r) is dict and r.get('role')=='preparation:receptor_derived_pdb' and r.get('sha256')==sha(raw['receptor.pdb']) and r.get('size_bytes')==len(raw['receptor.pdb']) for r in source_inputs):refuse('PRESENT_PYMOL_INTEGRITY','Full receptor/source frame differs')
    projection = checked_projection(provenance, prep, sha(raw['receptor.pdb']))
    if projection and projection['note'] not in data.get('warnings', []):
        refuse('PRESENT_PROJECTION', 'Retained presentation lacks the scoring-receptor omission disclosure')
    atoms,residues,pr,pa=_source(raw['receptor.pdb'],amap);fact=facts(pose,atoms,residues,amap)
    if any(a['element'] in ('H','D') for a in atoms):refuse('PRESENT_PYMOL_TOPOLOGY','Retained receptor reader declares heavy bonds only; explicit-H source needs authoritative H connectivity, not distance guesses or deletion')
    if len({r['source_model'] for r in residues.values()})>1:refuse('PRESENT_PYMOL_TOPOLOGY','One unambiguous retained receptor model required; no model substitution')
    rows=json_object(raw['interactions.json'],'retained interactions').get('poses',[]);matched=[r for r in rows if type(r) is dict and r.get('pose_id')==pid]
    if len(matched)!=1 or _semantic_digest(matched[0].get('evidence'))!=_semantic_digest(pose.get('interaction')):refuse('PRESENT_PYMOL_INTEGRITY','Retained interaction record differs')
    # Only the selected pose's retained graph authority is claimed. An unrelated
    # pose's absent analysis must not silently change this view or its evidence.
    interaction=pose.get('interaction');metrics=interaction.get('metrics') if type(interaction) is dict else None
    topology=metrics.get('topology') if type(metrics) is dict else None
    if type(topology) is not dict or type(topology.get('template_resource_sha256')) is not str:refuse('PRESENT_PYMOL_TOPOLOGY','Selected source needs bound declared-heavy-graph resource identity; analysis absence is not zero contacts and no graph is guessed')
    mol_edges=checked_ligand(ligand,pose);graph=_declared_graph({'poses':[pose]},prep,pa,pr)
    fragments,breaks=_fragments(residues,atoms,prep,graph['edges']);edges,hidden=_display_edges(graph['edges'],fragments,residues,atoms)
    key_serials=sorted(n for k in fact['key_residue_keys'] for n in residues[k]['serials'])
    return dict(fact,pose=pose,case_id=data.get('case_id'),job_id=data.get('job_id'),source_result_digest=data['source_result_digest'],
        atoms=atoms,residues=residues,receptor_edges=edges,ligand_mol_edges=mol_edges,fragments=fragments,display_breaks=breaks,hidden_display_edges=hidden,graph_authority=graph['authority'],
        key_serials=key_serials,bindings=bindings,receptor_path=str(root/'receptor.pdb'),ligand_path=str(root/name),
        source_segi={str(int(s[6:11])):s[72:76].strip() for s in raw['receptor.pdb'].decode().splitlines() if s.startswith(('ATOM  ','HETATM'))},
        warnings=data.get('warnings'),receptor_projection=projection,qc=pose.get('qc'),rmsd_status=pose.get('rmsd_status'),score_units='kcal/mol (retained v1 contract)',
        zero_occupancy_serials=[a['serial'] for a in atoms if a['occupancy']==0],selector=selector)
