"""Ring-policy compatibility and synthetic representation checks; no native prep."""
import json
from pathlib import Path
from types import SimpleNamespace

import pytest

from aidd_docking.preparation.contracts import PreparationError
from aidd_docking.preparation.ligand import inspect_ligand, coordinate_error
from aidd_docking.preparation.rings import _legacy_ring_metadata, check_ring_metadata

FIXTURES = Path(__file__).parents[1]/'fixtures'/'cross_target'


@pytest.fixture(autouse=True)
def no_native_or_embedding(monkeypatch):
    from aidd_docking.core import process
    from rdkit.Chem import AllChem
    def denied(*args, **kwargs): pytest.fail('Software ring test attempted native process/embedding/optimization')
    monkeypatch.setattr(process.subprocess,'Popen',denied)
    for name in ('EmbedMolecule','EmbedMultipleConfs','MMFFOptimizeMoleculeConfs'):
        monkeypatch.setattr(AllChem,name,denied)


def eam():
    data = (FIXTURES/'BRD4'/'authority_ideal.sdf').read_bytes()
    return data, inspect_ligand(data,'sdf_3d_trusted')


def literal_sdf(smiles, *, is_3d=True):
    """Hand-assigned noncollapsed coordinates, NOT a conformer/modeling method.

    This independent tricyclic graph fixture tests the predicate and intent;
    arbitrary literal points carry no geometry/plausibility claim.
    """
    from rdkit import Chem
    mol=Chem.MolFromSmiles(smiles)
    assert mol is not None
    conf=Chem.Conformer(mol.GetNumAtoms());conf.Set3D(is_3d)
    for i in range(mol.GetNumAtoms()):
        conf.SetAtomPosition(i,(i*.8, (i%3)*1.1, (i%5)*.4 if is_3d else 0.0))
    mol.AddConformer(conf)
    return (Chem.MolToMolBlock(mol)+'\n$$$$\n').encode()


def test_eam_and_unrelated_tricyclic_graph():
    data, record=eam()
    assert record.ring_conformation['policy']=='fixed_ring_v2'
    assert record.ring_conformation['conformation']=='fixed_input_to_backend'
    assert record.ring_conformation['pucker_sampling'] is False
    assert len(record.heavy_indices)==30
    assert 'S' in record.stereo.values()
    other=inspect_ligand(literal_sdf('NC(=O)N1c2ccccc2C=Cc2ccccc21'),'sdf_3d_trusted')
    assert 7 in other.ring_conformation['ring_sizes']
    assert other.structural_key!=record.structural_key
    assert all(a.GetAtomicNum()>0 for a in record.molecule.GetAtoms())


@pytest.mark.parametrize('smiles',[
    'C1CCCCCC1',           # monocyclic seven
    'C1CCCCCCC1',          # eight
    'C1CCCCCCCCCCC1',      # macrocycle
    'C1CCC2(CC1)CCCCCC2',  # spiro
])
@pytest.mark.parametrize('intent',['smiles','sdf_2d','sdf_3d_trusted'])
def test_ring_topology_does_not_gate_inspection(smiles,intent):
    value=smiles.encode() if intent=='smiles' else literal_sdf(smiles,is_3d=intent=='sdf_3d_trusted')
    record=inspect_ligand(value,intent)
    assert record.ring_conformation['ring_sizes']
    assert record.ring_conformation['pucker_sampling'] is False
    assert bool(record.coordinates)==(intent!='smiles')


def test_bridged_ring_with_explicit_3d_stereo_is_inspected():
    record=inspect_ligand(literal_sdf('C1CC2CCC1C2'),'sdf_3d_trusted')
    rings=record.molecule.GetRingInfo().AtomRings()
    assert len(set(rings[0]) & set(rings[1]))>2
    assert record.stereo


def test_unspecified_bridged_stereo_still_refused():
    with pytest.raises(PreparationError) as error:
        inspect_ligand(b'C1CC2CCC1C2','smiles')
    assert error.value.code=='LIGAND_STEREO'


class RingGraph:
    """Literal ring-index fixtures isolate ambiguous ring intersections."""
    def __init__(self, atoms, bonds, *, sp3=()):
        self.atoms,self.bonds,self.sp3=atoms,bonds,set(sp3)
    def GetRingInfo(self): return SimpleNamespace(AtomRings=lambda:self.atoms,BondRings=lambda:self.bonds)
    def GetNumConformers(self): return 1
    def GetConformer(self): return SimpleNamespace(Is3D=lambda:True)
    def GetBondWithIdx(self,index):
        endpoints={0:(0,1),1:(2,3)}[index]
        return SimpleNamespace(GetBeginAtomIdx=lambda:endpoints[0],GetEndAtomIdx=lambda:endpoints[1])
    def GetAtomWithIdx(self,index): return SimpleNamespace(GetHybridization=lambda:'SP3' if index in self.sp3 else 'SP2')


def literal_rings():
    return RingGraph(((0,1,2,3,4,5,6),(0,1,7,8,9,10),(2,3,11,12,13)),
                     ((0,1,2,3,4,5,6),(0,7,8,9,10,11),(1,12,13,14,15)))


def test_legacy_manifest_intersections_and_sp3_bound():
    graph=literal_rings()
    assert _legacy_ring_metadata(graph,'sdf_3d_trusted') is not None
    graph.sp3={4,5,6}
    with pytest.raises(PreparationError,match='at most two'):_legacy_ring_metadata(graph,'sdf_3d_trusted')
    # A bridged partner sharing three atoms fails even with two other fusions.
    graph=literal_rings();graph.atoms+=((0,1,2,14,15),);graph.bonds+=((0,2,16,17,18),)
    with pytest.raises(PreparationError) as error:_legacy_ring_metadata(graph,'sdf_3d_trusted')
    assert error.value.code=='LIGAND_RING_TOPOLOGY'
    graph=literal_rings();graph.atoms+=((6,20,21,22,23),);graph.bonds+=((30,31,32,33,34),)
    with pytest.raises(PreparationError):_legacy_ring_metadata(graph,'sdf_3d_trusted')


def test_stereo_refusal_is_authority_mismatch_not_r_enantiomer():
    from rdkit import Chem
    from aidd_docking.preparation.stereo import ACCURATE_CIP
    data,record=eam()
    assert inspect_ligand(data,'sdf_3d_trusted',declared_stereo=record.stereo,declared_stereo_method=ACCURATE_CIP)
    wrong=dict(record.stereo)
    key=next(k for k,v in wrong.items() if v in ('R','S'))
    wrong[key]='R' if wrong[key]=='S' else 'S'
    with pytest.raises(PreparationError) as error:
        inspect_ligand(data,'sdf_3d_trusted',declared_stereo=wrong,declared_stereo_method=ACCURATE_CIP)
    assert error.value.code=='STATE_STEREO_MISMATCH'
    # Inverting geometry and declaration together is a different explicit state,
    # not a blanket rejection of an R label. No optimization/generation.
    mol=Chem.Mol(record.molecule)
    for atom in mol.GetAtoms():
        if atom.HasProp('_CIPCode'): atom.InvertChirality()
    conf=mol.GetConformer()
    for i in range(mol.GetNumAtoms()):
        x,y,z=conf.GetAtomPosition(i);conf.SetAtomPosition(i,(-x,y,z))
    reflected=(Chem.MolToMolBlock(mol)+'\n$$$$\n').encode()
    inverse=inspect_ligand(reflected,'sdf_3d_trusted')
    assert inverse.stereo[key]==wrong[key]
    assert inspect_ligand(reflected,'sdf_3d_trusted',declared_stereo=inverse.stereo,declared_stereo_method=ACCURATE_CIP)


def test_coordinate_and_element_refusals():
    from rdkit import Chem
    data,record=eam()
    mol=Chem.Mol(record.molecule)
    mol.GetConformer().SetAtomPosition(1,mol.GetConformer().GetAtomPosition(0))
    with pytest.raises(PreparationError) as error: inspect_ligand((Chem.MolToMolBlock(mol)+'\n$$$$\n').encode(),'sdf_3d_trusted')
    assert error.value.code=='LIGAND_COORDINATES'
    # Literal invalid scalar is not normalized into a finite coordinate.
    rows=data.splitlines(); rows[4]=b'       nan'+rows[4][10:]
    with pytest.raises(PreparationError): inspect_ligand(b'\n'.join(rows)+b'\n','sdf_3d_trusted')
    pseudo=data.replace(b'CL ',b'*  ',1)
    with pytest.raises(PreparationError):inspect_ligand(pseudo,'sdf_3d_trusted')


@pytest.mark.parametrize('mutation',[lambda x:dict(x,pucker_sampling=0),lambda x:dict(x,policy='other'),lambda x:None])
def test_ring_claim_validated_not_arbitrary_annotation(mutation):
    _,record=eam();expected=record.ring_conformation
    check_ring_metadata(expected,expected)
    with pytest.raises(PreparationError) as error:check_ring_metadata(mutation(expected),expected)
    assert error.value.code=='PAIR_RING_METADATA'
    with pytest.raises(PreparationError):check_ring_metadata(expected,None)


def test_cip_source_classifies_only_native_budget(monkeypatch):
    from rdkit import Chem
    from rdkit.Chem import rdCIPLabeler
    from aidd_docking.preparation.stereo import accurate_cip_copy
    mol=Chem.MolFromSmiles('CC')
    calls=[]
    native=RuntimeError('Max Iterations Exceeded in CIP label calculation')
    def budget(*args,**kwargs):calls.append(kwargs);raise native
    monkeypatch.setattr(rdCIPLabeler,'AssignCIPLabels',budget)
    with pytest.raises(PreparationError) as error:accurate_cip_copy(mol)
    assert error.value.code=='LIGAND_CIP_BUDGET' and error.value.__cause__ is native
    assert calls==[{'maxRecursiveIterations':100000}]
    other=RuntimeError('unrelated solver failure')
    def unrelated(*args,**kwargs):raise other
    monkeypatch.setattr(rdCIPLabeler,'AssignCIPLabels',unrelated)
    with pytest.raises(RuntimeError) as error:accurate_cip_copy(mol)
    assert error.value is other


def pdbqt(record):
    # Explicitly synthetic writer: all atoms retained, no charge calculation,
    # no Meeko call. Index and SMILES parity are checked by real consumers.
    from rdkit import Chem
    mol=Chem.Mol(record.molecule)
    for atom in mol.GetAtoms():atom.SetAtomMapNum(atom.GetIdx()+1)
    mapped=Chem.MolToSmiles(mol,canonical=False,isomericSmiles=True,allHsExplicit=True)
    params=Chem.SmilesParserParams();params.removeHs=False
    smol=Chem.MolFromSmiles(mapped,params)
    smiles_order=[a.GetAtomMapNum() for a in smol.GetAtoms()]
    for a in smol.GetAtoms():a.SetAtomMapNum(0)
    smiles=Chem.MolToSmiles(smol,canonical=False,isomericSmiles=True,allHsExplicit=True)
    # Noncanonical traversal retains the parsed order; test asserts downstream
    # chemical/bond validation, not mere presence of these remarks.
    lines=['REMARK SMILES '+smiles,'REMARK SMILES IDX '+' '.join(f'{j} {i}' for j,i in enumerate(smiles_order,1)),
           'REMARK INDEX MAP '+' '.join(f'{i+1} {i+1}' for i in range(len(record.elements))),'ROOT']
    types={'O':'OA','N':'NA','H':'HD'}
    for i,(element,xyz) in enumerate(zip(record.elements,record.coordinates),1):
        x,y,z=xyz
        lines.append(f'ATOM  {i:5d} {element:^4s} LIG L   1    {x:8.3f}{y:8.3f}{z:8.3f}{1.:6.2f}{0.:6.2f}    {0.:6.3f} {types.get(element,element)}')
    return '\n'.join(lines+['ENDROOT','TORSDOF 0'])+'\n'


def test_fixed_ring_mapping_materialization_and_explicit_bond_qc():
    from rdkit import Chem
    from aidd_docking.preparation.meeko_adapter import ligand_mapping,parse_pdbqt
    from aidd_docking.results._chemistry import authoritative,validate_mapping,materialize,coordinates,read_sdf
    from aidd_docking.results._geometry import pose_qc,bond_reference
    data,record=eam();record=authoritative(data)
    sdf_roundtrip=(Chem.MolToMolBlock(record.molecule)+'\n$$$$\n').encode()
    assert coordinate_error(record,inspect_ligand(sdf_roundtrip,'sdf_3d_trusted'))<=.0001
    text=pdbqt(record)
    mapped,merged,error=ligand_mapping(record,text)
    assert not merged and error<=.001
    retained={'schema_id':'aidd-preparation-atom-map-v1','sdf_index_base':0,'pdbqt_serial_base':1,
        'ligand_heavy_atoms':[{'original_index':i,'authoritative_index':i,'pdbqt_serial':mapped[i],'element':record.elements[i]} for i in record.heavy_indices],
        'ligand_hydrogens':[{'authoritative_index':i,'pdbqt_serial':mapped[i],'representation':'retained'} for i,e in enumerate(record.elements) if e=='H']}
    checked,missing,remarks=validate_mapping(record,retained,text)
    assert checked==mapped and not missing and remarks['smiles']
    pose_atoms=parse_pdbqt(text,ligand=True)
    pose,origins=materialize(record,checked,missing,pose_atoms)
    assert len(pose.GetRingInfo().AtomRings())==len(record.molecule.GetRingInfo().AtomRings())
    assert pose.GetNumBonds()==record.molecule.GetNumBonds()
    assert all(a.GetAtomicNum()>0 for a in pose.GetAtoms())
    assert max(abs(coordinates(pose)[i][a]-pose_atoms[mapped[i]].xyz[a]) for i in mapped for a in range(3))==0
    written=(Chem.MolToMolBlock(pose)+'\n$$$$\n').encode()
    reopened=read_sdf(written)
    assert max(abs(coordinates(pose)[i][a]-coordinates(reopened)[i][a]) for i in mapped for a in range(3))<=.0001
    job=SimpleNamespace(**{'center_'+a:'0' for a in 'xyz'},**{'box_'+a:'30' for a in 'xyz'})
    qc,_=pose_qc(record.molecule,pose,origins,bond_reference(record.molecule),pose_atoms,{},job,{'raw_boundary_violations':[]},1)
    assert qc['identity']['status']=='pass' and qc['bond_lengths']['status']=='pass'
    assert qc['stereo']['status']=='pass'
    # Break one explicit ring closure; unchanged QC must detect it.
    broken=Chem.Mol(pose);ring_atom=record.molecule.GetRingInfo().AtomRings()[0][0]
    conf=broken.GetConformer();x,y,z=conf.GetAtomPosition(ring_atom);conf.SetAtomPosition(ring_atom,(x+2,y,z))
    bad,_=pose_qc(record.molecule,broken,origins,bond_reference(record.molecule),pose_atoms,{},job,{'raw_boundary_violations':[]},1)
    assert bad['bond_lengths']['status']=='fail'


def mock_pair(tmp_path, data=None):
    """Real transaction/validators; literal adapter outputs, no chemistry prep."""
    import hashlib
    from aidd_docking.core.artifacts import ArtifactRef
    from aidd_docking.core.authorization import AuthorizationPolicy
    from aidd_docking.preparation import PreparationRequest,PreparationAdapters,prepare
    from aidd_docking.preparation.stereo import ACCURATE_CIP
    if data is None:
        data,record=eam()
    else:
        record=inspect_ligand(data,'sdf_3d_trusted')
    lines=[]
    for number,names in ((1,['N','CA','C','O','CB']),(2,['N','CA','C','O','CB','OXT'])):
        for j,name in enumerate(names):
            x,y,z=number*4+j*.2,j*.5,j*.3
            lines.append(f'ATOM  {len(lines)+1:5d} {name:^4s} ALA A{number:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{1.:6.2f}{0.:6.2f}          {name[0]:>2s}\n')
    receptor=''.join(lines).encode()
    def ref(name,payload):
        (tmp_path/name).write_bytes(payload)
        return ArtifactRef('source',name,hashlib.sha256(payload).hexdigest(),len(payload),'text/plain','synthetic')
    r,l=ref('protein.pdb',receptor),ref('input.sdf',data)
    request=PreparationRequest('literal','literal-job','state',r,'sdf_3d_trusted','prepared',
        {'source_sha256':r.sha256,'chains':['A'],'templates':{'A:1':'NALA','A:2':'CALA'},
         'termini':{'A':{'n':'charged','c':'charged'}},'disulfides':[],'ionization_confirmed':True},
        {'source_sha256':l.sha256,'state_id':'state','confirmed':True,'stereo':record.stereo,'stereo_method':ACCURATE_CIP},ligand=l)
    class LiteralLigand:
        def prepare(self,*args,**kwargs):
            assert kwargs['route']=='preserve'
            return data,{'adapter':'literal-return','route':'preserve'}
    class LiteralPDBQT:
        def prepare(self,record,**kwargs):return pdbqt(record),{'adapter':'literal-pdbqt','charge_model':'gasteiger'}
    class LiteralReceptor:
        def prepare(self,path,record,**kwargs):
            text=''
            for i,a in enumerate(record.atoms,1):
                x,y,z=a.xyz;name=a.key[3];element=a.element
                text+=f'ATOM  {i:5d} {name:^4s} {a.residue_name:3s} {a.key[0]}{int(a.key[1]):4d}    {x:8.3f}{y:8.3f}{z:8.3f}{1.:6.2f}{0.:6.2f}    {0.:6.3f} { {"O":"OA"}.get(element,element)}\n'
            return text,dict(record.templates),{'adapter':'literal-receptor','templates':dict(record.templates)}
    result=prepare(request,root=tmp_path,authorization=AuthorizationPolicy(allow_execute=True),
                   adapters=PreparationAdapters(LiteralLigand(),LiteralPDBQT(),LiteralReceptor()))
    assert result.status=='completed',[(f.code,f.message) for f in result.failures]
    return result.ready_pair


def rewrite_manifest(pair,tmp_path,change):
    from dataclasses import replace
    from aidd_docking.preparation.contracts import digest
    from aidd_docking.preparation.workflow import file_ref
    artifact=next(a for a in pair.artifacts if a.kind=='preparation_manifest')
    path=tmp_path/artifact.relative_path
    manifest=json.loads(path.read_bytes());change(manifest)
    manifest.pop('self_digest');manifest['self_digest']=digest(manifest)
    path.write_text(json.dumps(manifest,indent=2)+'\n')
    new_ref=file_ref(path,artifact.relative_path,kind='preparation_manifest')
    return replace(pair,artifacts=tuple(new_ref if a.kind=='preparation_manifest' else a for a in pair.artifacts))


def test_mock_transaction_manifest_claim_tamper_and_legacy_optional(tmp_path):
    from aidd_docking.preparation.workflow import read_checked_manifest
    pair=mock_pair(tmp_path)
    manifest=read_checked_manifest(pair,tmp_path)
    assert manifest['schema_id']=='aidd-preparation-v1'
    assert manifest['ligand_ring_conformation']['pucker_sampling'] is False
    assert any('no ring-pucker sampling' in v for v in manifest['warnings'])
    assert manifest['coordinate_checks']['sdf_heavy_max_axis_error']<=.0001
    assert manifest['coordinate_checks']['ligand_pdbqt_max_axis_error']<=.001
    # Rehashing is not authentication: semantic contradictions still fail.
    corrupt=rewrite_manifest(pair,tmp_path,lambda m:m['ligand_ring_conformation'].update(pucker_sampling=True))
    with pytest.raises(PreparationError) as error:read_checked_manifest(corrupt,tmp_path)
    assert error.value.code=='PAIR_RING_METADATA'
    # Historical v1 readers do not require optional annotations to exist.
    legacy=rewrite_manifest(corrupt,tmp_path,lambda m:m.pop('ligand_ring_conformation'))
    assert 'ligand_ring_conformation' not in read_checked_manifest(legacy,tmp_path)



def test_historical_seven_ring_manifest_remains_readable(tmp_path):
    from aidd_docking.preparation.workflow import read_checked_manifest
    data,record=eam()
    expected=_legacy_ring_metadata(record.molecule,'sdf_3d_trusted')
    pair=mock_pair(tmp_path,data)
    legacy=rewrite_manifest(pair,tmp_path,lambda m:m.update(ligand_ring_conformation=expected))
    assert read_checked_manifest(legacy,tmp_path)['ligand_ring_conformation']==expected
    corrupt=rewrite_manifest(legacy,tmp_path,lambda m:m['ligand_ring_conformation']['rings'][0]['atoms'].pop())
    with pytest.raises(PreparationError) as error:read_checked_manifest(corrupt,tmp_path)
    assert error.value.code=='PAIR_RING_METADATA'


def test_historical_small_ligand_manifest_without_optional_annotations(tmp_path):
    from aidd_docking.preparation.workflow import read_checked_manifest
    # Complete explicit-H methane, literal coordinates; no H generation.
    data=b'''methane
  manual            3D

  5  4  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    0.6300    0.6300    0.6300 H   0  0  0  0  0  0  0  0  0  0  0  0
   -0.6300   -0.6300    0.6300 H   0  0  0  0  0  0  0  0  0  0  0  0
   -0.6300    0.6300   -0.6300 H   0  0  0  0  0  0  0  0  0  0  0  0
    0.6300   -0.6300   -0.6300 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0  0  0  0
  1  3  1  0  0  0  0
  1  4  1  0  0  0  0
  1  5  1  0  0  0  0
M  END
$$$$
'''
    pair=mock_pair(tmp_path,data)
    assert 'ligand_ring_conformation' not in read_checked_manifest(pair,tmp_path)
    legacy=rewrite_manifest(pair,tmp_path,lambda m:m.pop('stereochemistry'))
    manifest=read_checked_manifest(legacy,tmp_path)
    assert manifest['schema_id']=='aidd-preparation-v1'
    assert 'ligand_ring_conformation' not in manifest and 'stereochemistry' not in manifest


def test_actual_adapter_pseudoatom_guard_with_injected_backend(monkeypatch):
    # Dependency injection is exclusively a test boundary, not a native run or
    # a substitute claim about actual Meeko production output.
    import sys
    from aidd_docking.preparation import meeko_adapter
    from aidd_docking.core.authorization import AuthorizationPolicy
    _,record=eam();calls=[]
    class LiteralBackend:
        def __init__(self,**kwargs):calls.append(kwargs)
        def prepare(self,molecule):return [SimpleNamespace(atoms=[SimpleNamespace(is_pseudo_atom=True)])]
    def no_writer(*a,**kw):pytest.fail('Pseudoatom setup reached writer')
    monkeypatch.setattr(meeko_adapter,'require_meeko',lambda:'0.8.0')
    monkeypatch.setitem(sys.modules,'meeko',SimpleNamespace(MoleculePreparation=LiteralBackend,PDBQTWriterLegacy=SimpleNamespace(write_string=no_writer)))
    with pytest.raises(PreparationError) as error:
        meeko_adapter.MeekoLigandAdapter().prepare(record,authorization=AuthorizationPolicy(allow_execute=True))
    assert error.value.code=='MEEKO_PSEUDOATOM'
    assert calls==[{'charge_model':'gasteiger','compute_charges':True,'merge_these_atom_types':('H',),'rigid_macrocycles':True}]
