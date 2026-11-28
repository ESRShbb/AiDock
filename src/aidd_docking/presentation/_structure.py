"""Private checked structure descriptor for the first-party publication renderer.

No provider assessment, source mutation or public API extension. Graph reuse is
restricted to the already-declared template/resource/segment identity. A digest
checks consistency, never authenticates a caller who can forge coherent inputs.
"""
from collections import defaultdict
from decimal import Decimal
import hashlib
import json
import math

from aidd_docking.entry._io import encode, sha, EntryError
from ._inputs import refuse,json_object
from ._geometry import ribbon_mesh,vdw_mesh,RADII

SCHEMA='aidd-presentation-structure-v1'
VERSION='1.0.0'


def _typed(value):
    if value is None:return ['null']
    if type(value) is bool:return ['bool',value]
    if type(value) in (int,float):
        if isinstance(value,float) and not math.isfinite(value):refuse('PRESENT_STRUCTURE_DATA','Nonfinite numeric value')
        decimal=Decimal(str(value));sign,digits,exponent=decimal.as_tuple();digits=''.join(map(str,digits))
        if not decimal:return ['number',0,'0',0]
        trimmed=digits.rstrip('0');exponent+=len(digits)-len(trimmed)
        return ['number',sign,trimmed,exponent]
    if type(value) is str:return ['string',value]
    if type(value) in (list,tuple):return ['array',[_typed(x) for x in value]]
    if type(value) is dict:
        if any(type(k) is not str for k in value):refuse('PRESENT_STRUCTURE_DATA','String object keys required')
        return ['object',[[k,_typed(value[k])] for k in sorted(value)]]
    refuse('PRESENT_STRUCTURE_DATA','Unsupported opaque value in retained data')


def _semantic_digest(value):return sha(json.dumps(_typed(value),separators=(',',':'),ensure_ascii=True).encode())
def _digest(structure):return sha(encode({k:v for k,v in structure.items() if k!='self_digest'}))
def _binding(raw):return {'sha256':sha(raw),'size_bytes':len(raw)}
def _triple(value):return type(value) is list and len(value)==3 and all(type(x) in (int,float) and math.isfinite(x) for x in value)


def _source(receptor_pdb,atom_map):
    from aidd_docking.preparation.repair import _parse
    lines,residues,parsed,_,_=_parse(receptor_pdb)
    if len(parsed)>20000:refuse('PRESENT_LIMIT','Full source receptor exceeds20000 atoms')
    model=None;segment=0;metadata={};seen={}
    for line in lines:
        if line.startswith('MODEL '):model=line[10:14].strip()
        if line.startswith('TER'):segment+=1
        if not line.startswith(('ATOM  ','HETATM')):continue
        serial=int(line[6:11]);rid=line[21]+':'+str(int(line[22:26]))+line[26].strip()
        ident=(model,segment,line[21],int(line[22:26]),line[26].strip(),line[17:20].strip())
        if rid in seen and seen[rid]!=ident:refuse('PRESENT_STRUCTURE_IDENTITY','Ambiguous chain/residue/insertion across source segments: '+rid)
        seen[rid]=ident;metadata[serial]=ident
    atoms=[dict(a,xyz=list(a['xyz'])) for a in parsed]
    if any(a['altloc'] or not 0<=a['occupancy']<=1 for a in atoms):refuse('PRESENT_STRUCTURE_IDENTITY','Unresolved altloc or unsupported occupancy')
    recorded=atom_map.get('receptor_atoms')
    if not isinstance(recorded,list) or _semantic_digest(atoms)!=_semantic_digest(recorded):refuse('PRESENT_STRUCTURE_MAPPING','Full atom map differs from exact source PDB records')
    mapped={};by_serial={}
    for a in atoms:
        ident=metadata[a['serial']];key='r-'+sha(encode(list(ident)))[:24]
        r=mapped.setdefault(key,{'key':key,'residue':a['resid'],'resname':a['resname'],'chain':ident[2],'number':ident[3],'insertion':ident[4],
                                'source_model':ident[0],'source_TER_segment':ident[1],'serials':[],'atom_names':{},'label':a['resid']+' '+a['resname']})
        if a['name'] in r['atom_names']:refuse('PRESENT_STRUCTURE_IDENTITY','Duplicate source atom name at '+a['resid'])
        r['serials'].append(a['serial']);r['atom_names'][a['name']]=a['serial'];by_serial[a['serial']]=dict(a,residue_key=key)
    return list(by_serial.values()),mapped,residues,parsed


def _declared_graph(data,manifest,atoms,residues):
    records=[p.get('interaction',{}).get('metrics',{}).get('topology',{}) for p in data['poses']]
    if any(type(r) is not dict or type(r.get('template_resource_sha256')) is not str for r in records):refuse('PRESENT_STRUCTURE_TOPOLOGY','Need retained declared-template resource identity for every pose; no distance-bond fallback')
    hashes={r['template_resource_sha256'] for r in records}
    if len(hashes)!=1 or None in hashes:refuse('PRESENT_STRUCTURE_TOPOLOGY','Need retained declared-template resource identity for every pose; no distance-bond fallback')
    from aidd_docking.review.prolif_provider import template_resource,receptor_topology,TopologyUnavailable
    try:
        templates,authority=template_resource(manifest)
        if authority['template_resource_sha256']!=next(iter(hashes)):refuse('PRESENT_STRUCTURE_TOPOLOGY','Installed template bytes differ from retained resource claim')
        from rdkit import Chem
        mol,source=receptor_topology(Chem,atoms,residues,manifest,templates)
    except EntryError:
        raise
    except (ImportError,ValueError) as exc:
        refuse('PRESENT_STRUCTURE_TOPOLOGY','Declared heavy graph unavailable: '+str(exc))
    edges=[{'a':source[b.GetBeginAtomIdx()]['serial'],'b':source[b.GetEndAtomIdx()]['serial'],'order':b.GetBondTypeAsDouble()} for b in mol.GetBonds()]
    return {'edges':edges,'authority':authority,'scope':'Already-declared heavy graph only; no provider assessment or new H/state'}


def _pose_rows(data,atoms,residues,atom_map):
    by_serial={a['serial']:a for a in atoms};by_label={r['residue']:r for r in residues.values()};rows=[];ids=set()
    poses=data.get('poses')
    if not isinstance(poses,list) or not 1<=len(poses)<=20:refuse('PRESENT_STRUCTURE_POSE','Expected1..20 retained poses')
    for index,pose in enumerate(poses):
        if type(pose) is not dict:refuse('PRESENT_STRUCTURE_POSE','Pose record must be an object')
        pid=pose.get('id')
        if type(pid) is not str or not 0<len(pid)<=512 or pid in ids or type(pose.get('rank')) is not int or pose['rank']!=index+1:refuse('PRESENT_STRUCTURE_POSE','Invalid/duplicate pose ID or rank')
        ids.add(pid)
        if type(pose.get('score')) not in (int,float) or not math.isfinite(pose['score']):refuse('PRESENT_STRUCTURE_POSE','Score must be finite numeric, not bool')
        ligand=pose.get('atoms')
        if not isinstance(ligand,list) or not 1<=len(ligand)<=512 or any(type(a) is not dict or type(a.get('index')) is not int or a['index']!=i or not _triple(a.get('xyz')) for i,a in enumerate(ligand)):refuse('PRESENT_STRUCTURE_MAPPING','Incomplete indexed ligand coordinates')
        mapping=atom_map.get('pose_maps',{}).get(pid)
        if not isinstance(mapping,list) or any(type(m) is not dict for m in mapping) or _semantic_digest(mapping)!=_semantic_digest(pose.get('mapping')):refuse('PRESENT_STRUCTURE_MAPPING','Pose map identity differs at '+pid)
        for m in mapping:
            if type(m.get('authoritative_index')) is not int or (m.get('pdbqt_serial') is not None and type(m['pdbqt_serial']) is not int):refuse('PRESENT_STRUCTURE_MAPPING','Actual integer map identities required')
        if sorted(m['authoritative_index'] for m in mapping)!=list(range(len(ligand))):refuse('PRESENT_STRUCTURE_MAPPING','Pose map is not complete')
        for b in pose.get('bonds',[]):
            if any(type(b.get(k)) is not int or not 0<=b[k]<len(ligand) for k in ('a','b')) or type(b.get('order')) not in (int,float) or b['order'] not in (1,1.5,2,3):refuse('PRESENT_STRUCTURE_MAPPING','Invalid retained ligand graph')
        interaction=pose.get('interaction')
        if type(interaction) is not dict or type(interaction.get('metrics')) is not dict:refuse('PRESENT_STRUCTURE_EVENT','Retained interaction object/metrics required')
        metrics=interaction['metrics'];events=metrics.get('events',[])
        if not isinstance(events,list) or len(events)>20000:refuse('PRESENT_LIMIT','Unsupported event inventory')
        keys=[];event_keys=[]
        for e in events:
            if type(e) is not dict:refuse('PRESENT_STRUCTURE_EVENT','Event must be an object')
            r=by_label.get(e.get('residue'));serials=e.get('protein_atom_serials');names=e.get('protein_atom_names');li=e.get('ligand_atom_indices')
            if r is None or [e.get(k) for k in ('chain','number','insertion','resname')]!=[r[k] for k in ('chain','number','insertion','resname')] or type(e.get('number')) is not int:refuse('PRESENT_STRUCTURE_EVENT','Wrong source residue identity in event')
            if not isinstance(serials,list) or not serials or any(type(s) is not int for s in serials) or len(set(serials))!=len(serials) or not isinstance(names,list) or len(names)!=len(serials):refuse('PRESENT_STRUCTURE_EVENT','Incomplete source event serial/name lists')
            for s,n in zip(serials,names):
                a=by_serial.get(s)
                if type(s) is not int or a is None or a['residue_key']!=r['key'] or a['name']!=n:refuse('PRESENT_STRUCTURE_EVENT','Wrong event serial, segment or atom name')
            if not isinstance(li,list) or not li or any(type(i) is not int or not 0<=i<len(ligand) for i in li) or len(set(li))!=len(li):refuse('PRESENT_STRUCTURE_EVENT','Wrong authoritative ligand event indices')
            if e.get('type') not in metrics.get('assessed_types',[]):refuse('PRESENT_STRUCTURE_EVENT','Event belongs to an unassessed class')
            keys.append(r['key']);event_keys.append(r['key'])
        rows.append({'pose_id':pid,'rank':pose['rank'],'score':pose['score'],'residue_keys':sorted(set(keys)),
                     'event_residue_keys':event_keys,'event_count':len(events),'interaction_status':pose['interaction'].get('status'),
                     'outcome':metrics.get('outcome'),'not_assessed_types':metrics.get('not_assessed_types',{})})
    return rows


def _fragments(residues,atoms,manifest,edges):
    from aidd_docking.preparation.repair import _within
    declared=manifest.get('adapters',{}).get('receptor',{}).get('reviewed_segments');labels={r['residue']:k for k,r in residues.items()};breaks=[];fragments=[]
    if not isinstance(declared,list) or not declared or any(not isinstance(s,list) or not s for s in declared):refuse('PRESENT_STRUCTURE_TOPOLOGY','Complete declared receptor segments required')
    flat=[r for s in declared for r in s]
    if len(flat)!=len(set(flat)) or set(flat)!=set(labels):refuse('PRESENT_STRUCTURE_TOPOLOGY','Declared segments must cover full source exactly')
    pairs={frozenset((b['a'],b['b'])) for b in edges};by_serial={a['serial']:a for a in atoms}
    for segment_index,segment in enumerate(declared):
        run=[];previous=None
        for label in segment:
            key=labels[label];r=residues[key];r['reviewed_segment']=segment_index;names=r['atom_names'];missing=sorted({'N','CA','C','O'}-set(names))
            if missing:
                if len(run)>=2:fragments.append(run)
                run=[];previous=None;breaks.append({'before':label,'reason':'missing backbone','missing':missing});continue
            reason=None
            if previous is not None:
                p=residues[previous];pn=p['atom_names']
                if (p['source_model'],p['source_TER_segment'],p['chain'])!=(r['source_model'],r['source_TER_segment'],r['chain']):reason='source model/TER/chain boundary'
                elif r['number']-p['number'] not in (0,1):reason='source sequence numbering gap'
                elif frozenset((pn['C'],names['N'])) not in pairs:reason='no declared peptide edge'
                elif not _within(math.dist(by_serial[pn['C']]['xyz'],by_serial[names['N']]['xyz']),1.1,1.7):reason='display continuity outside existing C-N1.1..1.7A bounds'
                elif math.dist(by_serial[pn['CA']]['xyz'],by_serial[names['CA']]['xyz'])<1e-6:reason='coincident alpha carbons'
            if reason:
                if len(run)>=2:fragments.append(run)
                run=[];breaks.append({'after':residues[previous]['residue'],'before':label,'reason':reason})
            run.append(key);previous=key
        if len(run)>=2:fragments.append(run)
    if not fragments:refuse('PRESENT_STRUCTURE_UNAVAILABLE','No faithful continuous backbone ribbon; complete mapped backbone and declared connectivity needed')
    return fragments,breaks


def _frame(points,padding):
    bounds=[[min(p[k] for p in points),max(p[k] for p in points)] for k in range(3)]
    return {'center':[(a+b)/2 for a,b in bounds],'span':max(10,max(b-a for a,b in bounds)+padding),'yaw':-.15,'pitch':.12,'zoom':1}


def _display_edges(edges,fragments,residues,atoms):
    allowed=set();by_serial={a['serial']:a for a in atoms}
    for fragment in fragments:
        for a,b in zip(fragment,fragment[1:]):allowed.add(frozenset((residues[a]['atom_names']['C'],residues[b]['atom_names']['N'])))
    visible=[];hidden=[]
    for e in edges:
        a,b=by_serial[e['a']],by_serial[e['b']]
        if a['residue_key']!=b['residue_key'] and {a['name'],b['name']}=={'C','N'} and frozenset((e['a'],e['b'])) not in allowed:
            hidden.append(dict(e,reason='Declared peptide edge retained but hidden at unsupported display continuity'))
        else:visible.append(e)
    return visible,hidden


def _build_structure(data,*,receptor_pdb,atom_map,preparation_manifest,data_bytes=None,_graph=None):
    """Explicit render-only transform; _graph is a labelled synthetic-test seam.

    Real retained writer never exposes _graph. Its graph comes from exact
    existing declared-state resource bindings, not user plugins or inference.
    """
    if type(data) is not dict or data.get('schema_id')!='aidd-presentation-v1':refuse('PRESENT_STRUCTURE_DATA','Unchanged v1 scientific payload required')
    if any(type(b) is not bytes for b in (receptor_pdb,atom_map,preparation_manifest)):refuse('PRESENT_STRUCTURE_DATA','Exact source bytes required')
    amap=json_object(atom_map,'source atom map');manifest=json_object(preparation_manifest,'source preparation manifest')
    if data_bytes is not None and _semantic_digest(json_object(data_bytes,'parent data'))!=_semantic_digest(data):refuse('PRESENT_STRUCTURE_DATA','Parent data bytes and payload differ')
    atoms,residues,parsed_residues,parsed_atoms=_source(receptor_pdb,amap);serials={a['serial']:a for a in atoms}
    if not isinstance(data.get('receptor'),list) or any(type(a) is not dict or type(a.get('serial')) is not int for a in data['receptor']):refuse('PRESENT_STRUCTURE_MAPPING','Pocket source atom list required')
    for a in data['receptor']:
        source=serials.get(a.get('serial'))
        if source is None or any(_typed(v)!=_typed(source.get(k)) for k,v in a.items()):refuse('PRESENT_STRUCTURE_MAPPING','Pocket atom does not match full receptor')
    rows=_pose_rows(data,atoms,residues,amap)
    graph=_declared_graph(data,manifest,parsed_atoms,parsed_residues) if _graph is None else dict(_graph,injected_synthetic_test_graph=True)
    edges=graph.get('edges')
    if not isinstance(edges,list) or len(edges)>50000:refuse('PRESENT_STRUCTURE_TOPOLOGY','Bounded explicit protein graph required')
    seen=set()
    for b in edges:
        if type(b) is not dict or any(type(b.get(k)) is not int or b[k] not in serials for k in ('a','b')) or b['a']==b['b'] or type(b.get('order')) not in (int,float) or b['order'] not in (1,1.5,2,3):refuse('PRESENT_STRUCTURE_TOPOLOGY','Bad declared graph endpoints/order')
        pair=frozenset((b['a'],b['b']))
        if pair in seen:refuse('PRESENT_STRUCTURE_TOPOLOGY','Duplicate declared graph edge')
        seen.add(pair)
    fragments,breaks=_fragments(residues,atoms,manifest,edges)
    display_edges,hidden_edges=_display_edges(edges,fragments,residues,atoms)
    cartoon=ribbon_mesh(fragments,residues,serials);surface=vdw_mesh(atoms)
    all_keys={k for row in rows for k in row['residue_keys']};pocket_points=[a['xyz'] for a in atoms if a['residue_key'] in all_keys]
    pocket_points += [a['xyz'] for p in data['poses'] for a in p['atoms']]
    descriptor={'schema_id':SCHEMA,'version':VERSION,'data_semantic_sha256':_semantic_digest(data),'source_bindings':{'data':_binding(data_bytes if data_bytes is not None else encode(data)),
                 'receptor_pdb':_binding(receptor_pdb),'atom_map':_binding(atom_map),'preparation_manifest':_binding(preparation_manifest)},
                'atoms':atoms,'residues':list(residues.values()),'protein_bonds':edges,'display_protein_bonds':display_edges,'hidden_display_edges':hidden_edges,'graph_authority':{k:v for k,v in graph.items() if k!='edges'},
                'pose_maps':amap['pose_maps'],'pose_rows':rows,'fragments':fragments,'display_breaks':breaks,'cartoon':cartoon,'surface':surface,
                'presets':{'pocket':dict(_frame(pocket_points,6),surface=True,labels=True),'overview':dict(_frame([a['xyz'] for a in atoms],8),surface=False,labels=False)},
                'claim':'First-party display geometry only; no source/H/state/score/QC/interaction/RMSD changes. Self digest is consistency, not authentication.',
                'warnings':['Secondary classes are local torsion-supported display glyphs, not experimental/DSSP assignments or inferred H bonds.',
                            'Surface is a sampled VDW exterior, neutral opacity0.15, not energy/electrostatics or biological importance.',
                            'Unassigned secondary geometry remains thin coil; missing backbone/unsupported continuity is broken, never reconstructed.'],
                'self_digest':''}
    descriptor['self_digest']=_digest(descriptor);_validate_structure(data,descriptor)
    return descriptor


def _validate_structure(data,s):
    _typed(s)
    if type(s) is not dict or s.get('schema_id')!=SCHEMA or s.get('version')!=VERSION or s.get('self_digest')!=_digest(s):refuse('PRESENT_STRUCTURE_INTEGRITY','Invalid structure schema/version/digest')
    if s.get('data_semantic_sha256')!=_semantic_digest(data):refuse('PRESENT_STRUCTURE_INTEGRITY','Structure belongs to a different scientific payload')
    bindings=s.get('source_bindings',{})
    if set(bindings)!={'data','receptor_pdb','atom_map','preparation_manifest'} or any(type(v) is not dict or type(v.get('sha256')) is not str or len(v['sha256'])!=64 or any(c not in '0123456789abcdef' for c in v['sha256']) or type(v.get('size_bytes')) is not int or v['size_bytes']<0 for v in bindings.values()):refuse('PRESENT_STRUCTURE_INTEGRITY','Exact source binding records required')
    atoms=s.get('atoms');residue_list=s.get('residues')
    if not isinstance(atoms,list) or not 1<=len(atoms)<=20000 or not isinstance(residue_list,list):refuse('PRESENT_STRUCTURE_MAPPING','Missing full atom/residue inventory')
    if any(type(a) is not dict or type(a.get('serial')) is not int for a in atoms) or any(type(r) is not dict or type(r.get('key')) is not str for r in residue_list):refuse('PRESENT_STRUCTURE_MAPPING','Actual source serial/key types required')
    by_serial={a.get('serial'):a for a in atoms};residues={r.get('key'):r for r in residue_list}
    if len(by_serial)!=len(atoms) or len(residues)!=len(residue_list) or any(type(a.get('serial')) is not int or not _triple(a.get('xyz')) or type(a.get('residue_key')) is not str or a['residue_key'] not in residues for a in atoms):refuse('PRESENT_STRUCTURE_MAPPING','Duplicate/invalid source identities')
    if len({r.get('residue') for r in residues.values()})!=len(residues):refuse('PRESENT_STRUCTURE_IDENTITY','Ambiguous source residue labels')
    for r in residues.values():
        if type(r.get('number')) is not int or not isinstance(r.get('serials'),list) or any(type(v) is not int or v not in by_serial or by_serial[v]['residue_key']!=r['key'] for v in r['serials']):refuse('PRESENT_STRUCTURE_MAPPING','Residue/source serial map disagrees')
        if type(r.get('atom_names')) is not dict or any(type(v) is not int or v not in by_serial or by_serial[v]['name']!=k for k,v in r['atom_names'].items()):refuse('PRESENT_STRUCTURE_MAPPING','Source atom-name inventory differs')
        if len(r['atom_names'])!=len(r['serials']) or set(r['atom_names'].values())!=set(r['serials']) or r.get('label')!=r['residue']+' '+r.get('resname',''):refuse('PRESENT_STRUCTURE_MAPPING','Source name/label inventory differs')
    if {v for r in residues.values() for v in r['serials']}!=set(by_serial):refuse('PRESENT_STRUCTURE_MAPPING','Incomplete full source residue coverage')
    for a in data.get('receptor',[]):
        source=by_serial.get(a.get('serial'))
        if source is None or any(_typed(v)!=_typed(source.get(k)) for k,v in a.items()):refuse('PRESENT_STRUCTURE_MAPPING','Structure pocket differs from retained data')
    if _semantic_digest(_pose_rows(data,atoms,residues,{'pose_maps':s.get('pose_maps')}))!=_semantic_digest(s.get('pose_rows')):refuse('PRESENT_STRUCTURE_EVENT','Pose/event residue index differs')
    edges=s.get('protein_bonds');fragments=s.get('fragments')
    if not isinstance(edges,list) or len(edges)>50000 or any(type(b) is not dict or any(type(b.get(k)) is not int or b[k] not in by_serial for k in ('a','b')) for b in edges):refuse('PRESENT_STRUCTURE_TOPOLOGY','Invalid declared graph endpoints')
    if not isinstance(fragments,list) or any(not isinstance(f,list) or len(f)<2 or any(type(k) is not str or k not in residues or not {'N','CA','C','O'}<=set(residues[k]['atom_names']) for k in f) for f in fragments):refuse('PRESENT_GEOMETRY','Invalid separated backbone fragments')
    visible,hidden=_display_edges(edges,fragments,residues,atoms)
    if _semantic_digest(visible)!=_semantic_digest(s.get('display_protein_bonds')) or _semantic_digest(hidden)!=_semantic_digest(s.get('hidden_display_edges')):refuse('PRESENT_GEOMETRY','Hidden continuity edges disagree')
    for mesh in (s.get('surface'),s.get('cartoon')):
        if type(mesh) is not dict or not isinstance(mesh.get('vertices'),list) or not 1<=len(mesh['vertices'])<=60000 or not isinstance(mesh.get('faces'),list) or not 1<=len(mesh['faces'])<=120000:refuse('PRESENT_LIMIT','Missing or oversized display mesh')
        if any(not _triple(p) for p in mesh['vertices']) or any(type(f) is not list or len(f)!=3 or len(set(f))!=3 or any(type(i) is not int or not 0<=i<len(mesh['vertices']) for i in f) for f in mesh['faces']):refuse('PRESENT_GEOMETRY','Invalid display mesh vertices/indices')
    surface=s['surface']
    if surface.get('opacity')!=.15 or type(surface.get('opacity')) not in (int,float) or type(surface.get('spacing_angstrom')) not in (int,float) or not .5<=surface['spacing_angstrom']<=1 or _semantic_digest(surface.get('radii_angstrom'))!=_semantic_digest(RADII):refuse('PRESENT_GEOMETRY','Unsupported surface fidelity/opacity/radii')
    if any(a.get('element') not in RADII for a in atoms):refuse('PRESENT_STRUCTURE_ELEMENT','Missing explicit source display radius')
    step=surface['spacing_angstrom'];low=[math.floor(min(a['xyz'][k]-RADII[a['element']] for a in atoms)/step)-1 for k in range(3)];high=[math.ceil(max(a['xyz'][k]+RADII[a['element']] for a in atoms)/step)+1 for k in range(3)]
    expected_bounds=[[i*step for i in low],[low[k]*step+(high[k]-low[k])*step for k in range(3)]]
    if _semantic_digest(surface.get('bounds'))!=_semantic_digest(expected_bounds) or any(not all(expected_bounds[0][k]<=p[k]<=expected_bounds[1][k] for k in range(3)) for p in surface['vertices']):refuse('PRESENT_GEOMETRY','Exterior mesh escapes its recorded source-derived bounds')
    if len(surface.get('normals',[]))!=len(surface['vertices']) or any(not _triple(n) or not .99<=sum(x*x for x in n)<=1.01 for n in surface['normals']):refuse('PRESENT_GEOMETRY','Invalid exterior normals')
    if len(s['cartoon'].get('face_classes',[]))!=len(s['cartoon']['faces']):refuse('PRESENT_GEOMETRY','Ribbon class inventory differs')
    for name in ('pocket','overview'):
        f=s.get('presets',{}).get(name,{})
        if not _triple(f.get('center')) or type(f.get('span')) not in (int,float) or not math.isfinite(f['span']) or f['span']<=0 or any(type(f.get(k)) not in (int,float) or not math.isfinite(f[k]) for k in ('yaw','pitch','zoom')) or type(f.get('surface')) is not bool or type(f.get('labels')) is not bool:refuse('PRESENT_GEOMETRY','Invalid fixed preset camera')
    return s
