"""Synthetic text and parsing-only diagnostics; scientific execution is mocked."""
from dataclasses import replace
import hashlib
from pathlib import Path

import pytest
from aidd_docking.core.artifacts import ArtifactRef
from aidd_docking.core.authorization import AuthorizationPolicy
from aidd_docking.preparation import (GenerationPolicy, PreparationAdapters, PreparationRequest, inspect_preparation, prepare)
from aidd_docking.preparation.contracts import digest

# Hand-authored ethene, with all explicit hydrogens and a planar trusted frame.
SDF = b'''ethene
  manual            3D

  6  5  0  0  0  0  0  0  0  0999 V2000
    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
    1.3400    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
   -0.5400    0.9300    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
   -0.5400   -0.9300    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    1.8800    0.9300    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
    1.8800   -0.9300    0.0000 H   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  2  0  0  0  0
  1  3  1  0  0  0  0
  1  4  1  0  0  0  0
  2  5  1  0  0  0  0
  2  6  1  0  0  0  0
M  END
$$$$
'''


def atom_line(serial, name, residue, chain, number, xyz, element, *, pdbqt=False, charge=0.0):
    x,y,z=xyz
    base=f'ATOM  {serial:5d} {name:^4s} {residue:3s} {chain}{number:4d}    {x:8.3f}{y:8.3f}{z:8.3f}'
    if pdbqt:
        return f'{base}{1.0:6.2f}{0.0:6.2f}    {charge:6.3f} { {'O':'OA'}.get(element,element)}\n'
    return f'{base}{1.0:6.2f}{0.0:6.2f}          {element:>2s}\n'


def receptor_text():
    # Hand-authored two-residue ALA model; no biological/research input.
    lines=[]
    for number,names in ((1,['N','CA','C','O','CB']),(2,['N','CA','C','O','CB','OXT'])):
        for idx,name in enumerate(names):
            lines.append(atom_line(len(lines)+1,name,'ALA','A',number,(number*4+idx*.2,idx*.5,idx*.3),name[0]))
    return ''.join(lines).encode()


def ref(tmp_path, name, data):
    (tmp_path/name).write_bytes(data)
    return ArtifactRef('source',name,hashlib.sha256(data).hexdigest(),len(data),'text/plain','synthetic')


def request(tmp_path, *, intent='sdf_3d_trusted', sdf=SDF, smiles='C=C', output='prepared'):
    receptor=ref(tmp_path,'source.pdb',receptor_text())
    if intent=='sdf_2d':
        sdf=sdf.replace(b'3D',b'2D')
    ligand=ref(tmp_path,'source.sdf',sdf) if intent!='smiles' else None
    ligand_data=smiles.encode() if ligand is None else sdf
    return PreparationRequest('case-1','job-1','state-1',receptor,intent,output,
       receptor_state={'source_sha256':receptor.sha256,'chains':['A'],'templates':{'A:1':'NALA','A:2':'CALA'},
                       'termini':{'A':{'n':'charged','c':'charged'}},'disulfides':[],'ionization_confirmed':True},
       ligand_state={'source_sha256':hashlib.sha256(ligand_data).hexdigest(),'state_id':'state-1','confirmed':True,'stereo':{}},
       ligand=ligand,smiles=smiles if ligand is None else None)


class LigandMock:
    def __init__(self, sdf=SDF):
        self.sdf=sdf; self.calls=[]
    def prepare(self, record, **kwargs):
        self.calls.append(kwargs)
        return self.sdf, {'adapter':'mock-ligand','route':kwargs['route'],'settings':vars(kwargs['policy']),
                          'transformations':['synthetic_return_only']}


class LigandPDBQTMock:
    def __init__(self):
        self.calls=0
    def prepare(self, record, **kwargs):
        self.calls+=1
        lines=['REMARK INDEX MAP 1 1 2 2\nROOT\n']
        for serial,index in enumerate(record.heavy_indices,1):
            lines.append(atom_line(serial,record.elements[index],'LIG','L',1,record.coordinates[index],'C',pdbqt=True))
        return ''.join(lines)+'ENDROOT\nTORSDOF 0\n', {'adapter':'mock-pdbqt','charge_model':'gasteiger'}


class ReceptorMock:
    def __init__(self):
        self.calls=0
    def prepare(self, input_path, record, **kwargs):
        self.calls+=1
        text=''.join(atom_line(i,a.key[3],a.residue_name,a.key[0],int(a.key[1]),a.xyz,a.element,pdbqt=True)
                     for i,a in enumerate(record.atoms,1))
        return text,dict(record.templates),{'adapter':'mock-receptor','templates':dict(record.templates)}


def adapters(sdf=SDF):
    return PreparationAdapters(LigandMock(sdf),LigandPDBQTMock(),ReceptorMock())


@pytest.mark.parametrize('changes',[
 {'case_id':'../escape'}, {'job_id':''}, {'ligand_state_id':'a/b'}, {'output_dir':'../x'},
 {'output_dir':'/x'}, {'output_dir':'a//b'}, {'smiles':'C=C'}, {'ligand':None},
 {'source_intent':'guess'}, {'source_intent':'smiles'}, {'receptor':'file'}, {'receptor_state':{'v':float('nan')}},
])
def test_invalid_requests(tmp_path, changes):
    with pytest.raises(ValueError):
        replace(request(tmp_path),**changes)


@pytest.mark.parametrize('value',[Path('x'),object(),{1:'x'},(1,),float('inf')])
def test_strict_json(value):
    with pytest.raises(ValueError):
        digest({'x':value})


@pytest.mark.parametrize('changes',[{'seed':1},{'threads':2},{'force_field':'UFF'},{'max_iterations':True}])
def test_provisional_policy_cannot_silently_change(changes):
    with pytest.raises(ValueError):
        GenerationPolicy(**changes)


def test_inspection_is_pure(tmp_path):
    req=request(tmp_path)
    before={p.name:p.read_bytes() for p in tmp_path.iterdir()}
    result=inspect_preparation(req,root=tmp_path)
    assert result.status=='inspected' and result.ligand_route=='preserve'
    assert before=={p.name:p.read_bytes() for p in tmp_path.iterdir()}


@pytest.mark.parametrize('policy',[None,AuthorizationPolicy(),{'allow_execute':True},object()])
def test_permission_before_any_adapter(tmp_path,policy):
    req=request(tmp_path); mocks=adapters()
    result=prepare(req,root=tmp_path,authorization=policy,adapters=mocks)
    assert result.status=='blocked' and result.failures[0].code=='EXECUTION_NOT_AUTHORIZED'
    assert mocks.ligand.calls==[] and mocks.ligand_pdbqt.calls==mocks.receptor.calls==0
    assert not (tmp_path/'prepared').exists()


def test_explicit_adapters_required(tmp_path):
    result=prepare(request(tmp_path),root=tmp_path,authorization=AuthorizationPolicy(allow_execute=True))
    assert result.status=='blocked' and result.failures[0].code=='ADAPTER_REQUIRED'


def test_artifact_digest_and_state_bound(tmp_path):
    req=request(tmp_path)
    bad=replace(req.receptor,sha256='f'*64)
    assert inspect_preparation(replace(req,receptor=bad),root=tmp_path).status=='blocked'
    for field in ('receptor_state','ligand_state'):
        state=dict(getattr(req,field),source_sha256='a'*64)
        assert inspect_preparation(replace(req,**{field:state}),root=tmp_path).status=='blocked'
    with pytest.raises(ValueError):
        replace(req.receptor,sha256='bad')
