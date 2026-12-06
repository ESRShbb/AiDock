"""Literal retained bundles; no preparation, docking, interaction or rendering."""
import builtins
import copy
import csv
import io
import json
from pathlib import Path

import pytest
from rdkit import Chem

from aidd_docking.core.digests import canonical_json
from aidd_docking.entry._io import EntryError,encode,sha
from aidd_docking.presentation import export_complexes
from aidd_docking.presentation import _complexes as subject
from aidd_docking.presentation._inputs import FILES


@pytest.fixture(autouse=True)
def no_science_or_providers(monkeypatch):
    from aidd_docking.core import process
    from aidd_docking.backends.vina_native import NativeVinaRunner
    from aidd_docking.preparation.repair import PDBFixerAdapter
    from aidd_docking.preparation.ligand import RDKitLigandAdapter
    from aidd_docking.preparation.meeko_adapter import MeekoLigandAdapter,MeekoReceptorAdapter
    import aidd_docking.results as results
    def denied(*a,**k):pytest.fail('Text export attempted science/provider/child work')
    monkeypatch.setattr(process.subprocess,'Popen',denied)
    monkeypatch.setattr(NativeVinaRunner,'run_job',denied)
    for cls in (PDBFixerAdapter,RDKitLigandAdapter,MeekoLigandAdapter,MeekoReceptorAdapter):
        monkeypatch.setattr(cls,'prepare',denied)
    monkeypatch.setattr(results,'deliver_results',denied)
    monkeypatch.setattr(Chem,'AddHs',denied)
    original=builtins.__import__
    def guarded(name,*a,**k):
        if name.split('.')[0] in ('prolif','pymol','pymol2','MDAnalysis','openmm','pdbfixer'):denied()
        return original(name,*a,**k)
    monkeypatch.setattr(builtins,'__import__',guarded)


def atom(serial,name,element,xyz,*,chain='A',number=1,occupancy=1.):
    x,y,z=xyz
    return f'ATOM  {serial:5d} {name:>4s} UNK {chain}{number:4d}A   {x:8.3f}{y:8.3f}{z:8.3f}{occupancy:6.2f}  0.00          {element:>2s}  \n'


def ref(kind,name,data):return {'kind':kind,'relative_path':name,'sha256':sha(data),'size_bytes':len(data)}


def resign(c,*,receptor=False):
    if receptor:
        data=c['receptor'].read_bytes();r=ref('receptor_derived_pdb','preparation/receptor_derived.pdb',data)
        c['manifest']['outputs'][0]=r;c['provenance']['inputs'][0]=dict(r,role='preparation:receptor_derived_pdb')
    m=c['manifest'];m['self_digest']=sha(canonical_json({k:v for k,v in m.items() if k!='self_digest'}).encode())
    md=encode(m);(c['prep']/'preparation_manifest.json').write_bytes(md)
    p=c['provenance'];p['preparation_manifest_reference']=ref('preparation_manifest','preparation/preparation_manifest.json',md)
    p['outputs']=[ref(n,n,(c['bundle']/n).read_bytes()) for n in sorted(FILES-{'provenance.json'})]
    (c['bundle']/'provenance.json').write_bytes(encode(p))


def fixture(tmp_path,n=2,*,ter='none',failed=False):
    root=tmp_path/'results';root.mkdir();prep=tmp_path/'preparation';prep.mkdir()
    source='REMARK literal retained receptor\n'+atom(7,'C1','C',(0.,0.,0.),occupancy=0.)+atom(8,'C2','C',(1.,0.,0.),occupancy=.5)+atom(9,'C3','C',(2.,0.,0.))
    if ter!='none':source+=f'TER   {9 if ter=="collision" else 50:5d}      UNK A   1A\n'
    source+='CONECT    7    8\nEND\n';receptor=prep/'receptor_derived.pdb';receptor.write_text(source)
    rr=ref('receptor_derived_pdb','preparation/receptor_derived.pdb',source.encode())
    qr=ref('receptor_pdbqt','preparation/receptor.pdbqt',b'literal bound receptor identity')
    m={'schema_id':'aidd-preparation-v1','request':{'case_id':'literal','job_id':'job'},
       'coordinate_checks':{'receptor_pdbqt_max_axis_error':0.0},'outputs':[rr,qr],
       'warnings':['Retained zero occupancy is unobserved, not resolved structure']}
    mapping=[{'authoritative_index':i,'pdbqt_serial':{0:1,1:2,5:3}.get(i)} for i in range(6)]
    p={'schema_id':'aidd-result-provenance-v1','case_id':'literal','job_id':'job','pose_count':n,
       'inputs':[dict(rr,role='preparation:receptor_derived_pdb'),dict(qr,role='preparation:receptor_pdbqt'),
                 {'role':'preparation:ligand_authoritative','sha256':'a'*64}],
       'atom_mapping':{'authoritative_to_pdbqt':mapping},'input_limitations':['Synthetic only; no affinity interpretation']}
    qs=[];rows=[];sdf=[];qt=[]
    # Explicit methanol topology and literal H coordinates, not AddHs/embedding.
    coords=[(0.,0.,0.),(1.43,0.,0.),(-.36,1.03,0.),(-.36,-.515,.892),(-.36,-.515,-.892),(1.8,.86,0.)]
    for rank in range(1,n+1):
        rw=Chem.RWMol()
        for e in ('C','O','H','H','H','H'):rw.AddAtom(Chem.Atom(e))
        for a,b in ((0,1),(0,2),(0,3),(0,4),(1,5)):rw.AddBond(a,b,Chem.BondType.SINGLE)
        mol=rw.GetMol();Chem.SanitizeMol(mol);conf=Chem.Conformer(6);conf.Set3D(True)
        xyz=[(x,y+5.+rank*.2,z) for x,y,z in coords]
        for i,v in enumerate(xyz):conf.SetAtomPosition(i,v)
        mol.AddConformer(conf);score=-8.+rank*.1
        checks={k:{'status':'not_assessed','reason':'literal unknown'} for k in ('identity','stereo','bond_lengths','box','receptor_contact')}
        if failed and rank==2:checks['box']={'status':'fail','reason':'literal retained failing check'}
        rmsd={'status':'not_assessed','value_angstrom':None,'reason':'no reference'}
        q={'rank':rank,'status':'fail' if failed and rank==2 else 'not_assessed','checks':checks,'rmsd':rmsd}
        qs.append(q)
        for k,v in {'rank':str(rank),'vina_affinity_kcal_mol':str(score),'authoritative_sha256':'a'*64,
                    'authoritative_to_pdbqt':json.dumps(mapping),'result_qc':json.dumps(checks),'reference_rmsd':json.dumps(rmsd)}.items():mol.SetProp(k,v)
        out=io.StringIO();w=Chem.SDWriter(out);w.write(mol);w.close();sdf.append(out.getvalue())
        lines=[]
        for i,sid in ((0,1),(1,2),(5,3)):
            e=('C','O','H')[sid-1];base=atom(sid,e+str(sid),e,xyz[i],chain='L').rstrip('\n')
            lines.append(base[:66]+'    '+f'{0.:6.3f} '+' '+{'O':'OA','H':'HD'}.get(e,e))
        qt.append(f'MODEL {rank}\nREMARK VINA RESULT: {score} 0 0\nROOT\n'+'\n'.join(lines)+'\nENDROOT\nTORSDOF 0\nENDMDL\n')
        rows.append([rank,score,'not_assessed','not_assessed',
                     *(checks[k]['status'] for k in ('identity','stereo','bond_lengths','box','receptor_contact')),q['status']])
    (root/'poses.sdf').write_text(''.join(sdf));(root/'poses.pdbqt').write_text(''.join(qt))
    out=io.StringIO();w=csv.writer(out);w.writerow(['rank','vina_affinity_kcal_mol','rmsd_angstrom','rmsd_status','identity','stereo','bond_lengths','box','receptor_contact','pose_status']);w.writerows(rows)
    (root/'scores.csv').write_text(out.getvalue());(root/'qc.json').write_bytes(encode({'pose_count':n,'poses':qs}))
    (root/'failures.json').write_bytes(encode([{'rank':2,'code':'literal_failed_box'}] if failed else []));(root/'README.md').write_text('Immutable retained bundle\n')
    c={'bundle':root,'prep':prep,'receptor':receptor,'manifest':m,'provenance':p,'output':tmp_path/'complexes.pdb'}
    resign(c);return c


def run(c):return export_complexes(c['bundle'],c['receptor'],c['output'])
def hashes(root):return {str(p.relative_to(root)):sha(p.read_bytes()) for p in root.rglob('*') if p.is_file()}


@pytest.mark.parametrize('n',[1,2,20])
@pytest.mark.parametrize('ter',['none','valid','collision'])
def test_all_models_exact_same_run_coordinates_and_boundaries(tmp_path,n,ter):
    c=fixture(tmp_path,n,ter=ter);before=(hashes(c['bundle']),hashes(c['prep']))
    source=subject.checked_inputs(c['bundle'],c['receptor']);report=run(c);data=c['output'].read_bytes()
    assert report['pose_count']==n and report['state_counts']=={'not_assessed':n}
    assert report['receptor_occupancy_counts']=={'zero':1,'fractional':1,'one':1}
    assert report['ligand_atom_counts']=={'total':6,'mapped_heavy':2,'mapped_polar_h':1,'mapped_nonpolar_h':0,'unmapped_merged_nonpolar_h':3}
    assert [a['pdbqt_serial'] for a in report['ligand_atom_map']]==[1,2,None,None,None,3]
    assert report['retained_warnings']['preparation_warnings']==c['manifest']['warnings']
    assert (hashes(c['bundle']),hashes(c['prep']))==before
    assert len(list(c['bundle'].iterdir()))==7 and data.endswith(b'END\n')
    lines=data.decode().splitlines();models=[];blocks=[]
    assert all(len(l)<=80 for l in lines)
    for rank in range(1,n+1):
        start=lines.index(f'MODEL     {rank:4d}');end=lines.index('ENDMDL',start);block=lines[start+1:end];blocks.append(block)
        assert [l for l in block if l.startswith('ATOM')]==[l for l in c['receptor'].read_text().splitlines() if l.startswith('ATOM')]
        assert sum(l.startswith('TER') for l in block)==1
        ligand=[l for l in block if l.startswith('HETATM')];assert len(ligand)==6
        assert all(len(l)==80 for l in ligand)
        assert not any(l.startswith(('REMARK','CONECT','SEQRES')) for l in block)
        all_serials=[int(l[6:11]) for l in block if l.startswith(('ATOM','HETATM','TER   '))]
        assert len(all_serials)==len(set(all_serials))
        for line,a in zip(ligand,source['poses'][rank-1]['atoms']):
            actual=[float(line[x:y]) for x,y in ((30,38),(38,46),(46,54))]
            assert max(abs(x-y) for x,y in zip(actual,a['xyz']))<=.001
        models.append([(l[6:30],l[54:]) for l in ligand])
        assert f'MODEL {rank} RANK {rank} POSE_ID' in data.decode()
        assert f'MODEL {rank} VINA_KCAL_MOL {source["poses"][rank-1]["score"]!r}' in data.decode()
    assert all(v==models[0] for v in models)
    if n>1:assert blocks[0]!=blocks[1]  # literal rank2 is deliberately distinct
    edges=[]
    for i,l in enumerate(lines):
        if l.startswith('CONECT'):
            assert i>max(j for j,v in enumerate(lines) if v=='ENDMDL')
            ids=[int(l[j:j+5]) for j in range(6,len(l),5)]
            assert len(ids)<=5
            edges.extend((ids[0],v) for v in ids[1:])
    assert len(edges)==10 and all((b,a) in edges for a,b in edges)
    assert all(report['ligand_serial_range'][0]<=a<=report['ligand_serial_range'][1] for edge in edges for a in edge)
    audit=report['ter_display_audit'][0]
    assert audit['endpoint']=={'chain':'A','number':'1','insertion':'A','resname':'UNK'}
    if ter=='valid':assert audit['old_serial']==audit['new_serial']==50
    if ter=='collision':
        assert audit['old_serial']==9 and audit['new_serial']==10 and audit['reason']=='atom_serial_collision'
        assert 'atom_serial_collision' in data.decode()


def test_connectivity_chunking_and_fixed_numeric_limits():
    layout=[{'serial':100+i} for i in range(7)]
    rows=subject._connectivity([{'a':0,'b':i} for i in range(1,7)],layout)
    assert rows[:2]==[b'CONECT  100  101  102  103  104\n',b'CONECT  100  105  106\n']
    assert all(len(r.rstrip())<=31 for r in rows)
    assert subject._fixed(-.00001,8,3)=='   0.000'
    for value in (float('nan'),float('inf'),10000.,-1000.,True):
        with pytest.raises(EntryError) as error:subject._fixed(value,8,3)
        assert error.value.code=='COMPLEX_PDB'


def test_failed_and_unknown_states_are_preserved_not_filtered(tmp_path):
    c=fixture(tmp_path,failed=True);report=run(c)
    assert report['status']=='exported' and report['pose_count']==2
    assert report['state_counts']=={'not_assessed':1,'fail':1}
    assert report['models'][1]['pose_status']=='fail'
    assert report['retained_warnings']['failure_records']==[{'rank':2,'code':'literal_failed_box'}]
    assert b'MODEL        2\n' in c['output'].read_bytes()


def test_standard_TER_may_omit_trailing_blank_insertion_column(tmp_path):
    c=fixture(tmp_path,ter='valid');rows=[]
    for l in c['receptor'].read_text().splitlines(keepends=True):
        if l.startswith('ATOM'):l=l[:26]+' '+l[27:]
        elif l.startswith('TER'):l='TER      50      UNK A   1\n'
        rows.append(l)
    c['receptor'].write_text(''.join(rows));resign(c,receptor=True)
    report=run(c)
    assert report['ter_display_audit'][0]['reason']=='retained_unique'
    assert c['output'].read_bytes().count(b'TER      50      UNK A   1\n')==2


@pytest.mark.parametrize('kind,code',[('wrong_receptor','PRESENT_RECEPTOR'),('rank','PRESENT_POSES'),
    ('score','PRESENT_POSES'),('map','PRESENT_MAPPING'),('graph','PRESENT_MAPPING'),
    ('altloc','PRESENT_RECEPTOR'),('occupancy','COMPLEX_PDB'),('duplicate_atom','COMPLEX_INPUT'),
    ('ambiguous_TER','COMPLEX_PDB'),('split_residue','COMPLEX_PDB'),('bad_TER_endpoint','COMPLEX_PDB'),('overflow','COMPLEX_PDB'),
    ('chains','COMPLEX_PDB')])
def test_semantic_refusals_are_typed_and_leave_no_output(tmp_path,kind,code):
    c=fixture(tmp_path)
    if kind=='wrong_receptor':c['receptor'].write_bytes(c['receptor'].read_bytes()+b'REMARK changed\n')
    elif kind in ('rank','score'):
        path=c['bundle']/'scores.csv';s=path.read_text();path.write_text(s.replace('1,-7.9','2,-7.9',1) if kind=='rank' else s.replace('-7.9','-1.0',1));resign(c)
    elif kind=='map':c['provenance']['atom_mapping']['authoritative_to_pdbqt'][0]['authoritative_index']=True;resign(c)
    elif kind=='graph':
        path=c['bundle']/'poses.sdf';mols=list(Chem.ForwardSDMolSupplier(io.BytesIO(path.read_bytes()),removeHs=False))
        rw=Chem.RWMol(mols[1]);rw.ReplaceAtom(5,Chem.Atom('F'));mols[1]=rw.GetMol()
        out=io.StringIO();w=Chem.SDWriter(out)
        for mol in mols:w.write(mol)
        w.close();path.write_text(out.getvalue());resign(c)
    else:
        lines=c['receptor'].read_text().splitlines(keepends=True)
        if kind=='altloc':lines[1]=lines[1][:16]+'A'+lines[1][17:]
        elif kind=='occupancy':lines[1]=lines[1][:54]+' -0.10'+lines[1][60:]
        elif kind=='duplicate_atom':lines[2]=lines[2][:6]+lines[1][6:11]+lines[2][11:]
        elif kind=='ambiguous_TER':lines.insert(4,'TER\nTER\n')
        elif kind=='split_residue':lines.insert(2,'TER\n')
        elif kind=='bad_TER_endpoint':lines.insert(4,'TER      50      UNK B   1A\n')
        elif kind=='overflow':lines[3]=lines[3][:6]+'99999'+lines[3][11:]
        elif kind=='chains':lines=[atom(i+1,'C1','C',(0.,0.,0.),chain=v) for i,v in enumerate(subject.CHAINS)]+['END\n']
        c['receptor'].write_text(''.join(lines));resign(c,receptor=True)
    with pytest.raises(EntryError) as error:run(c)
    assert error.value.code==code and not c['output'].exists()
    assert not list(tmp_path.glob('.aidd-complexes-*'))


def test_same_rank_mapped_coordinate_mismatch_is_refused(tmp_path):
    c=fixture(tmp_path);p=c['bundle']/'poses.pdbqt';lines=p.read_text().splitlines(keepends=True)
    second=lines.index('MODEL 2\n')
    row=next(i for i in range(second,len(lines)) if lines[i].startswith('ATOM'))
    lines[row]=lines[row][:30]+f'{99.:8.3f}'+lines[row][38:]
    p.write_text(''.join(lines));resign(c)
    with pytest.raises(EntryError) as error:run(c)
    assert error.value.code=='PRESENT_MAPPING' and not c['output'].exists()


def test_serialized_rounding_is_checked_directly_against_mapped_PDBQT(tmp_path):
    c=fixture(tmp_path);path=c['bundle']/'poses.sdf'
    mols=list(Chem.ForwardSDMolSupplier(io.BytesIO(path.read_bytes()),removeHs=False))
    out=io.StringIO();writer=Chem.SDWriter(out)
    for mol in mols:
        conf=mol.GetConformer()
        for i in range(mol.GetNumAtoms()):
            xyz=conf.GetAtomPosition(i);conf.SetAtomPosition(i,(xyz.x+1.4306,xyz.y,xyz.z))
        writer.write(mol)
    writer.close();path.write_text(out.getvalue())
    qt=c['bundle']/'poses.pdbqt';lines=qt.read_text().splitlines(keepends=True)
    for i,line in enumerate(lines):
        if line.startswith('ATOM'):lines[i]=line[:30]+f'{float(line[30:38])+1.4296:8.4f}'+line[38:]
    qt.write_text(''.join(lines));resign(c)
    # The inherited SDF/PDBQT source gate passes at its allowed0.001 boundary;
    # output F8.3 rounding must not add another tolerance on top of that.
    assert len(subject.checked_inputs(c['bundle'],c['receptor'])['poses'])==2
    with pytest.raises(EntryError,match='same-rank PDBQT') as error:run(c)
    assert error.value.code=='COMPLEX_SERIALIZATION' and not c['output'].exists()


@pytest.mark.parametrize('value',[float('nan'),float('inf'),10000.,-1000.])
def test_formatter_defends_corrupt_reader_result_without_output(tmp_path,monkeypatch,value):
    c=fixture(tmp_path);source=subject.checked_inputs(c['bundle'],c['receptor'])
    source['poses'][1]['atoms'][2]['xyz'][0]=value
    monkeypatch.setattr(subject,'checked_inputs',lambda *a,**k:source)
    with pytest.raises(EntryError) as error:run(c)
    assert error.value.code=='COMPLEX_PDB' and not c['output'].exists()


def test_unrepresentable_atom_names_are_not_truncated():
    pose={'atoms':[{'index':i,'element':'Cl'} for i in range(100)],
          'mapping':[{'authoritative_index':i,'pdbqt_serial':i+1} for i in range(100)]}
    with pytest.raises(EntryError) as error:subject._ligand_layout(pose,'L',1)
    assert error.value.code=='COMPLEX_PDB'


def test_counting_retained_carbon_H_is_distinct_from_merged_H(tmp_path):
    c=fixture(tmp_path);pose=copy.deepcopy(subject.checked_inputs(c['bundle'],c['receptor'])['poses'][0])
    pose['mapping'][2]['pdbqt_serial']=4
    assert subject._counts(pose)=={'total':6,'mapped_heavy':2,'mapped_polar_h':1,'mapped_nonpolar_h':1,'unmapped_merged_nonpolar_h':2}
    pose['mapping'][5]['pdbqt_serial']=None
    with pytest.raises(EntryError) as error:subject._counts(pose)
    assert error.value.code=='COMPLEX_MAPPING' and not c['output'].exists()


@pytest.mark.parametrize('kind',['existing','directory','symlink','alias','hardlink','inside_bundle','limit'])
def test_destination_and_size_refusals(tmp_path,monkeypatch,kind):
    c=fixture(tmp_path);original=None
    if kind=='existing':c['output'].write_bytes(b'keep');original=b'keep'
    elif kind=='directory':c['output'].mkdir()
    elif kind=='symlink':c['output'].symlink_to(c['receptor'])
    elif kind=='alias':c['output']=c['receptor'];original=c['receptor'].read_bytes()
    elif kind=='hardlink':c['output'].hardlink_to(c['receptor']);original=c['receptor'].read_bytes()
    elif kind=='inside_bundle':c['output']=c['bundle']/'complexes.pdb'
    else:monkeypatch.setattr(subject,'MAX_OUTPUT_BYTES',100)
    with pytest.raises(EntryError):run(c)
    if original is not None:assert c['output'].read_bytes()==original
    if kind in ('inside_bundle','limit'):assert not c['output'].exists()


def test_completed_temp_atomic_link_short_writes_and_race(tmp_path,monkeypatch):
    c=fixture(tmp_path);real_link=subject.os.link;real_write=subject.os.write;seen=[]
    def write(fd,data):return real_write(fd,data[:17])
    def link(src,dst,**kw):
        assert not c['output'].exists()
        temp=c['output'].parent/src
        assert temp.read_bytes().endswith(b'END\n') and b'MODEL        2\n' in temp.read_bytes()
        seen.append(sha(temp.read_bytes()));return real_link(src,dst,**kw)
    monkeypatch.setattr(subject.os,'write',write);monkeypatch.setattr(subject.os,'link',link)
    report=run(c);assert seen==[report['output_sha256']]
    assert not list(tmp_path.glob('.aidd-complexes-*'))
    c['output']=tmp_path/'race.pdb'
    def race(src,dst,**kw):
        c['output'].write_bytes(b'other owner');return real_link(src,dst,**kw)
    monkeypatch.setattr(subject.os,'link',race)
    with pytest.raises(EntryError) as error:run(c)
    assert error.value.code=='COMPLEX_OUTPUT' and c['output'].read_bytes()==b'other owner'
    assert not list(tmp_path.glob('.aidd-complexes-*'))


@pytest.mark.parametrize('failure',['write','fsync','link','input_recheck'])
def test_publish_failure_cleanup(tmp_path,monkeypatch,failure):
    c=fixture(tmp_path)
    def denied(*a,**k):raise OSError('literal injected '+failure)
    if failure=='input_recheck':
        def changed(item):raise EntryError('ENTRY_INPUT_CHANGED','literal changed binding')
        monkeypatch.setattr(subject,'recheck_binding',changed)
    else:monkeypatch.setattr(subject.os,failure,denied)
    with pytest.raises(EntryError) as error:run(c)
    assert error.value.code==('ENTRY_INPUT_CHANGED' if failure=='input_recheck' else 'COMPLEX_OUTPUT')
    assert not c['output'].exists() and not list(tmp_path.glob('.aidd-complexes-*'))


@pytest.mark.parametrize('failure',['after_link_recheck','directory_fsync'])
def test_late_publish_failure_removes_only_owned_completed_target(tmp_path,monkeypatch,failure):
    c=fixture(tmp_path);source=subject.checked_inputs(c['bundle'],c['receptor']);calls=[]
    real_check=subject.recheck_binding;real_sync=subject.os.fsync
    if failure=='after_link_recheck':
        def changed(item):
            calls.append(item['role'])
            if len(calls)>len(source['records']):raise EntryError('ENTRY_INPUT_CHANGED','literal late change')
            return real_check(item)
        monkeypatch.setattr(subject,'recheck_binding',changed)
    else:
        def sync(fd):
            calls.append(fd)
            if len(calls)==2:raise OSError('literal directory fsync failure')
            return real_sync(fd)
        monkeypatch.setattr(subject.os,'fsync',sync)
    with pytest.raises(EntryError):run(c)
    assert not c['output'].exists() and not list(tmp_path.glob('.aidd-complexes-*'))


def test_interrupt_cleans_temporary_without_masking_interrupt(tmp_path,monkeypatch):
    c=fixture(tmp_path)
    def interrupt(*a,**k):raise KeyboardInterrupt('literal synthetic interruption')
    monkeypatch.setattr(subject.os,'write',interrupt)
    with pytest.raises(KeyboardInterrupt):run(c)
    assert not c['output'].exists() and not list(tmp_path.glob('.aidd-complexes-*'))


def test_serialized_wrong_rank_cannot_publish(tmp_path,monkeypatch):
    c=fixture(tmp_path);source=subject.checked_inputs(c['bundle'],c['receptor']);first=source['poses'][0]
    actual=subject._ligand_lines
    monkeypatch.setattr(subject,'_ligand_lines',lambda pose,layout:actual(first,layout))
    with pytest.raises(EntryError) as error:run(c)
    assert error.value.code=='COMPLEX_SERIALIZATION' and not c['output'].exists()


def test_cli_api_parity_and_import_side_effect_boundaries(tmp_path,capsys):
    from aidd_docking.entry.cli import main
    c=fixture(tmp_path);report=run(c);a=c['output'].read_bytes();c['output']=tmp_path/'cli.pdb'
    assert main(['export-complexes','--bundle',str(c['bundle']),'--receptor',str(c['receptor']),
                 '--output',str(c['output'])])==0
    receipt=json.loads(capsys.readouterr().out)
    assert receipt['output_sha256']==report['output_sha256'] and c['output'].read_bytes()==a
    assert receipt['state_counts']==report['state_counts'] and receipt['version']=='0.1.0a5'
    assert main(['export-complexes','--bundle',str(c['bundle']),'--receptor',str(c['receptor']),
                 '--output',str(c['output'])])==2
    assert json.loads(capsys.readouterr().err)['code']=='COMPLEX_OUTPUT'


def test_legacy_rank1_complex_and_help_remain_separate(tmp_path,monkeypatch,capsys):
    from aidd_docking.presentation.workflow import _complex
    from aidd_docking.entry.cli import main
    c=fixture(tmp_path);source=subject.checked_inputs(c['bundle'],c['receptor'])
    legacy,atommap=_complex(source,source['poses'][0]);run(c)
    assert _complex(source,source['poses'][0])==(legacy,atommap)
    assert legacy.count(b'END\n')==1 and b'MODEL' not in legacy
    def denied(*a,**k):pytest.fail('CLI help attempted result export')
    monkeypatch.setattr(subject,'checked_inputs',denied)
    with pytest.raises(SystemExit) as error:main(['--help'])
    assert error.value.code==0 and 'export-complexes' in capsys.readouterr().out


def test_projected_export_requires_scoring_receptor_and_discloses_omission(tmp_path):
    from aidd_docking.preparation.contracts import digest
    from test_presentation_connectivity import projection_receipts

    c = fixture(tmp_path)
    derived, pdbqt = c['manifest']['outputs']
    provenance, manifest = projection_receipts()
    request = manifest['request']
    request.update(c['manifest']['request'])
    manifest['request_digest'] = provenance['request_digest'] = digest(request)
    projection = manifest['receptor_projection']
    note = 'A:2 remains in the selected observations. The scoring receptor omits its incomplete stub and models A:1 as a charged C terminus.'
    projection.update(note=note, scoring_pdb_sha256=derived['sha256'], scoring_pdbqt_sha256=pdbqt['sha256'])
    manifest['site_preparation']['projection']['note'] = note
    manifest['outputs'] = [derived, pdbqt] + [r for r in manifest['outputs'] if r['kind'] != 'receptor_pdbqt']
    manifest['warnings'] = [note]
    c['manifest'].update(manifest)
    c['provenance'].update({k: v for k, v in provenance.items() if k != 'inputs'})
    c['provenance']['warnings'] = [note]
    c['provenance']['receptor_projection'] = projection.copy()
    c['provenance']['inputs'].extend(r for r in provenance['inputs'] if r['role'] != 'preparation:receptor_pdbqt')
    resign(c)
    observed = c['prep']/'receptor_source.pdb'
    observed.write_text(c['receptor'].read_text() + atom(15,'N','N',(0., 4., 0.),number=2))
    with pytest.raises(EntryError, match='exact derived PDB'):
        export_complexes(c['bundle'], observed, c['output'], preparation_manifest=c['prep']/'preparation_manifest.json')
    c['provenance']['warnings'] = []
    resign(c)
    with pytest.raises(EntryError, match='omission disclosure'):
        run(c)
    c['provenance']['warnings'] = [note]
    resign(c)
    report = run(c)
    assert report['receptor_projection'] == projection
    assert 'A:2 remains in the selected observations' in c['output'].read_text()
    assert not any(line.startswith('ATOM') and line[6:11].strip() == '15'
                   for line in c['output'].read_text().splitlines())
    assert len(list(c['bundle'].iterdir())) == 7


def test_projection_disclosure_has_its_own_result_note():
    from aidd_docking.results.bundle import _readme
    note = 'Literal scoring projection notice.'
    text = _readme('case', 'job', 'completed', 1, [], projection_note=note).decode('utf-8')
    assert '**评分受体的末端处理**\n\n' + note in text
    assert '**未观测受体模型' not in text
