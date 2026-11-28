"""Literal parsing/topology regressions; no molecular generation or native calls."""
import hashlib
import json
import math
from pathlib import Path

import pytest

from aidd_docking.preparation.contracts import PreparationError, digest
from aidd_docking.preparation.intake import _atom
from aidd_docking.preparation.site import reference_heavy_coordinates
from aidd_docking.preparation.repair import diagnose_receptor, _parse, _peptide_connection, RepairPolicy


@pytest.fixture(autouse=True)
def deny_native(monkeypatch):
    from aidd_docking.core import process
    from aidd_docking.preparation import PDBFixerAdapter
    from aidd_docking.preparation.ligand import RDKitLigandAdapter
    from aidd_docking.preparation.meeko_adapter import MeekoLigandAdapter, MeekoReceptorAdapter
    from aidd_docking.backends import vina_native
    def denied(*args, **kwargs):pytest.fail('Parsing/topology test attempted native/preparation/child execution')
    monkeypatch.setattr(process.subprocess,'Popen',denied)
    monkeypatch.setattr(vina_native,'resolve_vina_executable',denied)
    for cls in (PDBFixerAdapter,RDKitLigandAdapter,MeekoLigandAdapter,MeekoReceptorAdapter):
        monkeypatch.setattr(cls,'__init__',denied)
        monkeypatch.setattr(cls,'prepare',denied)


def atom(serial,name,element,xyz,*,record='HETATM',resname='LIG',chain='L',number=1,alt='',occupancy=1.):
    x,y,z=xyz
    return f'{record:<6}{serial:5d} {name:^4s}{alt or " "}{resname:3s} {chain}{number:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{occupancy:6.2f}{0.:6.2f}          {element:>2s}\n'


@pytest.mark.parametrize('symbol,expected',[('CL','Cl'),('Cl','Cl'),('cl','Cl'),('cL','Cl'),
    ('BR','Br'),('Br','Br'),('bR','Br'),('br','Br'),('C','C'),('c','C')])
def test_pdb_element_spelling_is_format_only(symbol,expected):
    line=atom(1,'CA',symbol,(1.125,2.25,3.5))
    assert _atom(line)['element']==expected
    assert reference_heavy_coordinates(line.encode()+b'END\n','pdb')==((1.125,2.25,3.5),)
    assert line[76:78].strip()==symbol  # no rewrite and no atom-name guessing


@pytest.mark.parametrize('symbol',['','Xx','XX','*','1C','C1','??','C\t'])
def test_unknown_or_missing_element_does_not_fall_back_to_atom_name(symbol):
    line=atom(1,'CL',symbol,(1.,2.,3.))
    with pytest.raises(PreparationError) as error:reference_heavy_coordinates(line.encode(),'pdb')
    assert error.value.code=='SITE_REFERENCE_FORMAT'
    with pytest.raises(PreparationError) as error:_atom(line)
    assert error.value.code=='INTAKE_PDB'


def test_original_eam_reference_preserves_every_original_heavy_point():
    root=Path(__file__).parents[1]/'fixtures/cross_target'
    data=(root/'BRD4/complex.pdb').read_bytes()
    expected=json.loads((root/'INDEX.json').read_bytes())['BRD4']['complex.pdb']['sha256']
    assert hashlib.sha256(data).hexdigest()==expected
    rows=[line for line in data.decode().splitlines(keepends=True)
          if line.startswith('HETATM') and line[21]=='A' and line[22:26].strip()=='1' and line[17:20]=='EAM']
    assert any(line[76:78]=='CL' for line in rows)
    pdb=''.join(rows).encode()+b'END\n'
    coords=reference_heavy_coordinates(pdb,'pdb')
    raw=tuple(tuple(float(line[a:b]) for a,b in ((30,38),(38,46),(46,54))) for line in rows if line[76:78].strip() not in ('H','D','T'))
    assert len(coords)==30 and coords==raw
    assert hashlib.sha256(data).hexdigest()==expected
    from aidd_docking.entry import preflight
    from aidd_docking.preparation.site import geometry_from_points
    report=preflight(root/'BRD4/complex.pdb',model=1,chains=['A'],
        reference={'chain':'A','number':'1','insertion':'','name':'EAM'},
        authority_sdf=root/'BRD4/authority_ideal.sdf')
    center,raw_size,size=geometry_from_points(coords)
    evidence=report['axes']['raw_site']['evidence']
    assert report['axes']['raw_site']['status']=='PASS'
    assert evidence['center']==list(center) and evidence['raw_size_angstrom']==list(raw_size)
    assert evidence['size_angstrom']==list(size)


def test_sdf_and_metal_capability_guards_not_relaxed():
    from aidd_docking.preparation.ligand import inspect_ligand
    sdf=b'one\nmanual\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    1.0000    2.0000    3.0000 Cl  0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n$$$$\n'
    assert reference_heavy_coordinates(sdf,'sdf')==((1.,2.,3.),)
    with pytest.raises(PreparationError):reference_heavy_coordinates(sdf.replace(b' Cl ',b' CL '),'sdf')
    assert _atom(atom(1,'MG','MG',(0.,0.,0.)))['element']=='Mg'
    with pytest.raises(PreparationError) as error:inspect_ligand(b'[Mg+2]','smiles')
    assert error.value.code=='LIGAND_CHEMISTRY'


def protein(*,broken_b=False,shared=False,right_labels=('A','B'),missing=(),ter=False,numbers=(11,12),second_chain='A'):
    """Two literal ALA residues. Each coherent normal pair is1.33 A; cross pairs exceed policy."""
    definitions=(('N',(-2.8,0.,0.)),('CA',(-1.4,0.,0.)),('C',(0.,0.,0.)),('O',(0.,1.2,0.)),('CB',(-1.4,1.5,0.)))
    second=(('N',(1.33,0.,0.)),('CA',(2.7,0.,0.)),('C',(4.1,0.,0.)),('O',(4.1,1.2,0.)),('CB',(2.7,1.5,0.)),('OXT',(5.3,0.,0.)))
    lines=[]
    for idx,defs in enumerate((definitions,second)):
        labels=('A','B') if idx==0 else right_labels
        for label in labels:
            shift=0. if label=='A' else 20. if broken_b and idx else 5.
            for name,xyz in defs:
                if (idx,label,name) in missing:continue
                if shared and ((idx==0 and name=='C') or (idx==1 and name=='N')):continue
                x,y,z=xyz
                lines.append(atom(len(lines)+1,name,name[0],(x,y+shift,z),record='ATOM',resname='ALA',
                    chain='A' if idx==0 else second_chain,number=numbers[idx],alt=label,occupancy=.5))
        if shared:
            name,xyz=('C',(0.,0.,0.)) if idx==0 else ('N',(1.33,0.,0.))
            lines.append(atom(len(lines)+1,name,name[0],xyz,record='ATOM',resname='ALA',
                chain='A' if idx==0 else second_chain,number=numbers[idx]))
        if ter and idx==0:lines.append('TER\n')
    return (''.join(lines)+'END\n').encode()


def connections(data,choices=None):
    return [i for i in diagnose_receptor(data,altloc_choices=choices)['issues']
            if i['code'] in ('fragment_break','connection_unknown','numbering_only_gap')]


def test_coherent_pairs_not_cross_product():
    data=protein();_,residues,_,_,_=_parse(data)
    status,pairs,missing=_peptide_connection(residues['A:11'],residues['A:12'],{},RepairPolicy())
    assert status=='continuous' and missing is False
    assert [(p['C_altloc'],p['N_altloc']) for p in pairs]==[('A','A'),('B','B')]
    assert [p['distance_angstrom'] for p in pairs]==pytest.approx([1.33,1.33])
    cross=[math.dist(a['xyz'],b['xyz']) for a in residues['A:11']['atoms'] if a['name']=='C'
           for b in residues['A:12']['atoms'] if b['name']=='N' and a['altloc']!=b['altloc']]
    assert len(cross)==2 and all(v>RepairPolicy().peptide_CN_max_angstrom for v in cross)
    assert connections(data)==[]
    assert connections(data,{'A:11':'A','A:12':'A'})==[]


def test_one_good_pair_does_not_rescue_other_or_selected_broken_pair():
    data=protein(broken_b=True)
    assert connections(data)[0]['code']=='connection_unknown'
    assert connections(data,{'A:11':'A','A:12':'A'})==[]
    issue=connections(data,{'A:11':'B','A:12':'B'})[0]
    assert issue['code']=='fragment_break'
    assert issue['evidence']['CN_distances_angstrom'][0]>10
    assert issue['evidence']['continuity']['selected_altlocs']=={'A:11':'B','A:12':'B'}


def test_shared_blank_endpoints_and_incompatible_labels():
    assert connections(protein(shared=True))==[]
    assert connections(protein(shared=True),{'A:11':'A','A:12':'B'})==[]
    assert connections(protein(),{'A:11':'A','A:12':'B'})[0]['code']=='connection_unknown'
    assert connections(protein(right_labels=('C',)))[0]['evidence']['CN_distances_angstrom']==[]


def test_missing_endpoint_candidate_is_not_hidden_by_a_good_pair():
    data=protein(missing=((0,'B','C'),))
    issue=connections(data)[0]
    assert issue['code']=='connection_unknown'
    assert issue['evidence']['continuity']['missing_endpoint_candidate'] is True
    assert connections(data,{'A:11':'A','A:12':'A'})==[]
    assert connections(data,{'A:11':'B','A:12':'B'})[0]['code']=='connection_unknown'
    assert any(i['code']=='missing_atoms' for i in diagnose_receptor(data)['issues'])


def test_explicit_ter_chains_numbering_and_missing_records_remain_evidence():
    issue=connections(protein(ter=True))[0]
    assert issue['code']=='fragment_break' and issue['evidence']['explicit_TER'] is True
    assert diagnose_receptor(protein(second_chain='B'))['chains']=={'A':['A:11'],'B':['B:12']}
    assert connections(protein(numbers=(11,23)))[0]['code']=='numbering_only_gap'
    marked=b'REMARK 465     ALA A    17\n'+protein(numbers=(11,23))
    assert connections(marked)[0]['code']=='fragment_break'


@pytest.mark.parametrize('choices',[{'A:99':'A'},{'A:11':'Z'},{'A:11':''},{'A:11':[]},[]])
def test_invalid_selection_refused(choices):
    with pytest.raises(PreparationError) as error:diagnose_receptor(protein(),altloc_choices=choices)
    assert error.value.code=='REPAIR_ALTLOC'


def resolved_plan(data):
    from aidd_docking.preparation import resolve_site,plan_pocket_preparation
    from aidd_docking.preparation.pocket import preparation_segments
    from aidd_docking.preparation.receptor import expand_receptor_state
    site={'method':'explicit','center':[0.,0.,0.],'size':[15.,15.,15.],
          'frame_id':'literal','frame_source':'hand-authored coordinate frame','confirmed':True}
    policy={'mode':'pocket_aware','reason':'Literal no-model test; chosen conformers only','altloc_choices':{'A:11':'A','A:12':'A'}}
    intent=resolve_site(data,site,preparation=policy)
    diag=diagnose_receptor(data,altloc_choices=policy['altloc_choices'])
    state={'source_sha256':hashlib.sha256(data).hexdigest(),'chains':['A'],
        'termini':{'A':{'n':'charged','c':'charged'}},'disulfides':[],'ionization_confirmed':True,
        'template_policy':{'preset':'standard_charged_v1','overrides':{}}}
    expanded,record=expand_receptor_state(data,state,segments=preparation_segments(diag))
    intent=resolve_site(data,site,preparation=policy,state_expansion=record)
    return plan_pocket_preparation(data,intent,expanded)


def test_selected_topology_state_plan_and_derived_bytes_agree():
    from aidd_docking.core.authorization import AuthorizationPolicy
    from aidd_docking.preparation.repair import execute_repair,validate_repair_plan,SiteContext
    data=protein();planned=resolved_plan(data)
    assert planned['blockers']==[] and planned['segments']==[['A:11','A:12']]
    plan=planned['repair_plan'];assert plan['target_state']['templates']=={'A:11':'NALA','A:12':'CALA'}
    bound=validate_repair_plan(data,plan)
    assert bound['self_digest']==plan['diagnosis_digest']
    derived,record,report=execute_repair(data,plan,authorization=AuthorizationPolicy(allow_execute=True))
    assert record.templates==plan['target_state']['templates']
    assert report['added_atoms']==[]
    assert all(i['source_serial'] for i in report['deleted_atoms'])
    original={a['serial']:a for a in _parse(data)[2]}
    assert {i['source_serial'] for i in report['deleted_atoms']}=={a['serial'] for a in original.values() if a['altloc']=='B'}
    assert {a['serial'] for a in _parse(derived)[2]}=={a['serial'] for a in original.values() if a['altloc']=='A'}
    for a in _parse(derived)[2]:
        assert a['altloc']=='' and original[a['serial']]['altloc']=='A'
        assert (a['xyz'],a['occupancy'],a['resid'],a['name'])==(original[a['serial']]['xyz'],original[a['serial']]['occupancy'],original[a['serial']]['resid'],original[a['serial']]['name'])
    # Issue IDs include site-distance evidence; use the plan's bound diagnosis.
    unbound=diagnose_receptor(data)
    alt=next(i for i in bound['issues'] if i['code']=='altloc' and i['residues']==['A:12'])
    raw_alt=next(i for i in unbound['issues'] if i['code']=='altloc' and i['residues']==['A:12'])
    assert bound['source_sha256']==unbound['source_sha256']==hashlib.sha256(data).hexdigest()
    assert bound['policy']==unbound['policy']==plan['policy']
    assert bound['site']==plan['site'] and unbound['site'] is None
    assert alt['evidence']==raw_alt['evidence'] and alt['residues']==raw_alt['residues']
    assert alt['distance']!=raw_alt['distance'] and alt['issue_id']!=raw_alt['issue_id']
    for issue in (alt,raw_alt):
        assert issue['issue_id']=='issue-'+digest({k:v for k,v in issue.items() if k!='issue_id'})[:20]
    assert alt['issue_id'] in plan['decisions'] and raw_alt['issue_id'] not in plan['decisions']
    assert plan['decisions'][alt['issue_id']]['altloc']=='A'
    # Change only the bound decision and outer digest, retaining the old diagnosis.
    corrupt=json.loads(json.dumps(plan))
    corrupt['decisions'][alt['issue_id']]['altloc']='B'
    corrupt['self_digest']=digest({k:v for k,v in corrupt.items() if k!='self_digest'})
    assert corrupt['diagnosis_digest']==plan['diagnosis_digest']
    incompatible=diagnose_receptor(data,site=SiteContext(**plan['site']),
        policy=RepairPolicy(**plan['policy']),altloc_choices={'A:11':'A','A:12':'B'})
    connection=next(i for i in incompatible['issues'] if i['code']=='connection_unknown' and i['residues']==['A:11','A:12'])
    assert connection['evidence']['continuity']['pairs']==[]
    assert connection['evidence']['continuity']['selected_altlocs']=={'A:11':'A','A:12':'B'}
    assert incompatible['self_digest']!=plan['diagnosis_digest']
    with pytest.raises(PreparationError,match='Site/policy/diagnosis changed') as error:
        validate_repair_plan(data,corrupt)
    assert error.value.code=='REPAIR_PLAN_DIGEST'


def test_site_first_public_plan_uses_choices_before_state_expansion(tmp_path):
    from aidd_docking.entry import run
    data=protein(broken_b=True);(tmp_path/'receptor.pdb').write_bytes(data)
    sdf=b'one\nmanual\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0\nM  END\n$$$$\n'
    (tmp_path/'ligand.sdf').write_bytes(sdf)
    rh,lh=(hashlib.sha256(v).hexdigest() for v in (data,sdf))
    text=f'''schema="aidd-single-entry-v2"
limitations=["Literal static software model, no chemistry or native acceptance"]
[job]
case_id="literal"
job_id="literal-job"
ligand_state_id="literal-state"
[receptor]
path="receptor.pdb"
sha256="{rh}"
selection="selected_protein"
[receptor.state]
source_sha256="{rh}"
chains=["A"]
disulfides=[]
ionization_confirmed=true
[receptor.state.termini.A]
n="charged"
c="charged"
[receptor.state.template_policy]
preset="standard_charged_v1"
[receptor.state.template_policy.overrides]
[ligand]
path="ligand.sdf"
sha256="{lh}"
selection="single_molecule"
source_intent="sdf_3d_trusted"
[ligand.state]
source_sha256="{lh}"
state_id="literal-state"
confirmed=true
[ligand.state.stereo]
[repair]
mode="pocket_aware"
reason="Selected literal conformers, no modeling"
[repair.altloc_choices]
"A:11"="A"
"A:12"="A"
[site]
method="explicit"
center=[0.0,0.0,0.0]
size=[15.0,15.0,15.0]
frame_id="literal"
frame_source="Hand-authored source coordinate frame"
confirmed=true
[vina]
seed=20260806
seed_source="docs/HANDOFF.md:RIGID-2 seed provenance (2026-08-06)"
seed_policy="frozen"
[authorization]
allow_execute=false
'''
    path=tmp_path/'reviewed.toml';path.write_text(text)
    plan=run(path,tmp_path/'future',mode='plan')
    assert plan['status']=='planned' and plan['run_directory_created'] is False
    assert plan['site_preparation']['segments']==[['A:11','A:12']]
    assert plan['site_preparation']['repair_plan']['target_state']['templates']=={'A:11':'NALA','A:12':'CALA'}
    assert not (tmp_path/'future').exists()
