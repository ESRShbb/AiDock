"""Literal local geometry and mocked native wiring; no science/native execution."""
import copy
import math
from types import SimpleNamespace

import pytest

from aidd_docking.core.authorization import AuthorizationPolicy, ExecutionNotAuthorizedError
from aidd_docking.preparation import repair
from aidd_docking.preparation.contracts import PreparationError
from aidd_docking.preparation._repair_geometry import (
    BOUNDS, Work, angle, oxt_position, violations, recover, require_geometry)
from aidd_docking.preparation._model_topology import TOPOLOGY

ALLOW=AuthorizationPolicy(allow_execute=True)
RING={'N':(-1.9,1.4,0.),'CA':(-.5,1.4,0.),'C':(0.,2.1,1.2),'O':(.6,3.1,1.2),
      'CB':(0.,0.,0.),'CG':(1.5,0.,0.),'CD1':(2.195,1.204,0.),'CD2':(2.195,-1.204,0.),
      'CE1':(3.585,1.204,0.),'CE2':(3.585,-1.204,0.),'CZ':(4.28,0.,0.)}
MISSING={'CD1','CD2','CE1','CE2','CZ'}
SIMPLE_PLAN={'segments':[['A:1','A:2']], 'target_state':{'disulfides':[]}}


@pytest.fixture(autouse=True)
def no_real_native(monkeypatch):
    from aidd_docking.core import process
    def denied(*a,**k):pytest.fail('Geometry software test attempted a real optional runtime/child')
    monkeypatch.setattr(process.subprocess,'Popen',denied)
    monkeypatch.setattr(repair,'_pdbfixer_runtime',denied)
    monkeypatch.setattr(repair,'_template_coordinates',denied)


def atoms(coords=RING,*,name='PHE',resid='A:2'):
    return {(resid,n):{'xyz':tuple(v),'resname':name,'element':n[0]} for n,v in coords.items()}


def added():return {('A:2',n) for n in MISSING}


def line(serial,n,name,r,xyz):
    x,y,z=xyz
    return f'ATOM  {serial:5d} {n:^4s} {name:3s} A{r:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{1.:6.2f}{0.:6.2f}          {n[0]:>2s}\n'


def source_pdb(*,ring=False,missing=()):
    if ring:
        first={'N':(-5.,2.5,0.),'CA':(-4.65,1.4,0.),'C':(-3.23,1.4,0.),'O':(-3.23,2.6,0.),'CB':(-4.65,1.4,1.5)}
        second=dict(RING,OXT=(-.1,2.6,2.3));name='PHE'
    else:
        first={'N':(-2.8,0.,0.),'CA':(-1.4,0.,0.),'C':(0.,0.,0.),'O':(0.,1.2,0.),'CB':(-1.4,1.5,0.)}
        second={'N':(1.33,0.,0.),'CA':(2.7,0.,0.),'C':(4.1,0.,0.),'O':(4.1,1.2,0.),'CB':(2.7,1.5,0.),'OXT':(5.3,0.,0.)};name='ALA'
    rows=[]
    for r,residue,coords in ((1,'ALA',first),(2,name,second)):
        for n,v in coords.items():
            if (r,n) not in missing:rows.append(line(len(rows)+1,n,residue,r,v))
    return (''.join(rows)+'END\n').encode()


def plan(data):
    diagnosis=repair.diagnose_receptor(data)
    segments=list(diagnosis['chains'].values())
    names={a['resid']:a['resname'] for a in repair._parse(data)[2]}
    target={'chains':['A'],'templates':{'A:1':'NALA','A:2':'C'+names['A:2']},
            'termini':{'A':{'n':'charged','c':'charged'}},'disulfides':[],'ionization_confirmed':True}
    decisions={i['issue_id']:{'disposition':'repair' if i['code']=='missing_atoms' else 'accept_unrepaired',
                            'reason':'Hand-authored software fixture only'} for i in diagnosis['issues']}
    return repair.create_repair_plan(data,site=None,decisions=decisions,target_state=target,
        segments=segments,reviewed_by='synthetic reviewer',review_reason='No native/chemical claim')


def fake_native(monkeypatch,data,output,*,sidechain_names=(),terminal=False):
    calls=[]
    class Residue:
        chain=SimpleNamespace(id='A');id='2';insertionCode=' '
    residue=Residue()
    class Fixer:
        def __init__(self,**kw):
            assert kw['pdbfile'].getvalue().encode()==data
            calls.append('constructor');self.topology='literal';self.positions='literal'
        def findMissingResidues(self):self.missingResidues={};calls.append('inventory_residues')
        def findMissingAtoms(self):
            self.missingAtoms={residue:[SimpleNamespace(name=n) for n in sidechain_names]} if sidechain_names else {}
            self.missingTerminals={residue:['OXT']} if terminal else {}
        def addMissingAtoms(self,**kw):
            assert self.missingTerminals=={} and self.missingResidues=={}
            assert kw=={'seed':20261025};calls.append('stock_builder')
    class Writer:
        @staticmethod
        def writeFile(topology,positions,stream,**kw):
            assert kw=={'keepIds':True};stream.write(output.decode())
    monkeypatch.setattr(repair,'_pdbfixer_runtime',lambda:(repair._pdbfixer_settings('1.12.0','8.6.1'),Fixer,
        SimpleNamespace(getPlatformByName=lambda n:n),Writer))
    def template(fixer,name):calls.append('loaded_template');assert name=='PHE';return RING
    monkeypatch.setattr(repair,'_template_coordinates',template)
    return calls


def test_oxt_exterior_bisector_and_degenerate_refusal():
    points={'CA':(-1.46,0.,0.),'C':(0.,0.,0.),'O':(.615,1.065211,0.)}
    original=copy.deepcopy(points);x=oxt_position(points)
    assert points==original and x==oxt_position(points)
    assert math.dist(points['C'],x)==pytest.approx(1.255,abs=1e-12)
    assert angle(points['CA'],points['C'],x)==pytest.approx(120.,abs=.001)
    assert angle(points['O'],points['C'],x)==pytest.approx(120.,abs=.001)
    assert x[2]==0 and math.dist(points['O'],x)>2.1
    for o in ((1.,0.,0.),(-1.,0.,0.),(0.,0.,0.)):
        with pytest.raises(PreparationError) as e:oxt_position(dict(points,O=o))
        assert e.value.code=='REPAIR_NEW_GEOMETRY'


def test_oxt_roles_are_topology_not_residue_number():
    p={'segments':[['X:5','X:8'],['X:40','X:80']]}
    diagnosis={'chains':{'X':['X:5','X:8','X:40','X:80']}}
    assert repair._oxt_roles(p,diagnosis,{('X:8','OXT'),('X:80','OXT')})==[
        {'residue':'X:8','role':'charged_fragment_end'},{'residue':'X:80','role':'chain_terminus'}]


@pytest.mark.parametrize('x',[(-.6275,1.086862,0.),(.30,.9,.8)])
def test_inverted_and_out_of_plane_terminal_geometry_rejected(x):
    coords={'CA':(-1.46,0.,0.),'C':(0.,0.,0.),'O':(.615,1.065211,0.),'OXT':x,'N':(-2.,1.,0.)}
    flags=violations(atoms(coords,name='GLY'),{('A:2','OXT')},SIMPLE_PLAN)
    assert flags and any(v['kind'] in ('angle','terminal_plane','nonbonded') for v in flags)
    with pytest.raises(PreparationError):require_geometry(atoms(coords,name='GLY'),{('A:2','OXT')},SIMPLE_PLAN)


def test_all_ring_closure_edges_angles_and_neighbor_checks():
    original=atoms();assert violations(original,added(),SIMPLE_PLAN)==[]
    collapsed=copy.deepcopy(original);collapsed[('A:2','CD1')]['xyz']=(.91,0.,0.)
    flags=violations(collapsed,added(),SIMPLE_PLAN)
    assert any(v['kind']=='nonbonded' and ['A:2','CB'] in v['atoms'] for v in flags)
    broken=copy.deepcopy(original);broken[('A:2','CE2')]['xyz']=(3.585,-1.204,3.)
    flags=violations(broken,added(),SIMPLE_PLAN)
    assert any(v['kind']=='bond' and {tuple(k) for k in v['atoms']}=={('A:2','CE2'),('A:2','CZ')} for v in flags)
    assert atoms()==original  # the checker never alters coordinates


@pytest.mark.parametrize('distance,ok',[(1.49,False),(1.50,True),(1.91,True)])
def test_inter_residue_contact_is_not_blanket_two_angstrom_failure(distance,ok):
    data=atoms();x,y,z=data[('A:2','CZ')]['xyz']
    data[('B:19','OG')]={'xyz':(x+distance,y,z),'element':'O','resname':'SER'}
    flags=violations(data,added(),SIMPLE_PLAN)
    assert (flags==[]) is ok
    if not ok:assert any(v['kind']=='nonbonded' and ['B:19','OG'] in v['atoms'] for v in flags)


def test_declared_covalent_neighbor_exclusion_and_no_observed_only_checks():
    data=atoms({'SG':(0.,0.,0.)},name='CYS',resid='A:2')
    data.update(atoms({'SG':(2.03,0.,0.)},name='CYS',resid='B:1'))
    p={'segments':[],'target_state':{'disulfides':[['A:2','B:1']]}}
    assert violations(data,{('B:1','SG')},p)==[]
    assert violations(atoms({'C':(0.,0.,0.),'CA':(0.,0.,0.),'O':(0.,0.,0.)}),set(),SIMPLE_PLAN)==[]


def test_chirality_is_checked_only_when_touched():
    coords=TOPOLOGY['residues']['ALA']['alpha_template'];data=atoms(coords,name='ALA')
    assert violations(data,{('A:2','CB')},SIMPLE_PLAN)==[]
    ca,n,c=(coords[k] for k in ('CA','N','C'))
    from aidd_docking.preparation._repair_geometry import cross,sub,dot,unit
    normal=unit(cross(sub(n,ca),sub(c,ca)));v=sub(coords['CB'],ca)
    reflected=tuple(x-2*dot(v,normal)*y for x,y in zip(coords['CB'],normal))
    data[('A:2','CB')]['xyz']=reflected
    assert any(f['kind']=='chirality_or_degeneracy' for f in violations(data,{('A:2','CB')},SIMPLE_PLAN))
    assert violations(data,set(),SIMPLE_PLAN)==[]


@pytest.mark.parametrize('name,moving,other',[('ILE','CG1','CG2'),('THR','OG1','CG2')])
def test_beta_stereo_cannot_flip_during_recovery(name,moving,other):
    from aidd_docking.preparation._repair_geometry import cross,sub,dot,unit
    coords=TOPOLOGY['residues'][name]['beta_template'];data=atoms(coords,name=name)
    assert violations(data,{('A:2',moving)},SIMPLE_PLAN)==[]
    cb=coords['CB'];normal=unit(cross(sub(coords['CA'],cb),sub(coords[other],cb)))
    v=sub(coords[moving],cb)
    data[('A:2',moving)]['xyz']=tuple(x-2*dot(v,normal)*n for x,n in zip(coords[moving],normal))
    assert any(f['kind']=='chirality_or_degeneracy' for f in violations(data,{('A:2',moving)},SIMPLE_PLAN))


def test_conditional_recovery_ring_determinism_anchors_and_budgets():
    data=atoms();data[('A:2','CD1')]['xyz']=(.91,0.,0.);original=copy.deepcopy(data)
    a,record=recover(data,added(),SIMPLE_PLAN,'A:2',RING)
    b,again=recover(data,added(),SIMPLE_PLAN,'A:2',RING)
    assert a==b and record==again and data==original
    assert len(record['candidates'])==12 and record['anchors']==['CA','CB','CG']
    assert record['selected_index']==0 and violations(a,added(),SIMPLE_PLAN)==[]
    assert math.dist(a[('A:2','CB')]['xyz'],a[('A:2','CD1')]['xyz'])>2.
    assert all(a[k]==v for k,v in original.items() if k not in added())
    work=Work();work.pairs=BOUNDS['max_pair_work']
    with pytest.raises(PreparationError,match='budget'):recover(data,added(),SIMPLE_PLAN,'A:2',RING,work=work)


def test_recovery_multiple_attachments_or_impossible_neighbors_refused():
    # An internal missing ring atom touches two observed anchors, not one tail.
    with pytest.raises(PreparationError,match='one connected missing subgraph'):
        recover(atoms(),{('A:2','CD1')},SIMPLE_PLAN,'A:2',RING)
    crowded=atoms()
    for i in range(12):
        theta=math.radians(30*i)
        # One observed obstacle at each rigid rotation of the first added atom.
        crowded[('B:'+str(i),'OG')]={'xyz':(2.195,1.204*math.cos(theta),1.204*math.sin(theta)),
                                  'resname':'SER','element':'O'}
    with pytest.raises(PreparationError,match='No acceptable12-angle'):
        recover(crowded,added(),SIMPLE_PLAN,'A:2',RING)


def test_real_adapter_wiring_skips_stock_terminal_placement_and_roundtrips(monkeypatch):
    data=source_pdb(missing={(2,'OXT')});p=plan(data)
    calls=fake_native(monkeypatch,data,data,terminal=True)
    derived,record,report=repair.execute_repair(data,p,authorization=ALLOW,adapter=repair.PDBFixerAdapter())
    tool=report['tool_settings']['missing_atoms']
    assert 'stock_builder' not in calls and 'loaded_template' not in calls
    assert tool['adapter']=='pdbfixer-standard-heavy-atoms-v2' and tool['pdbfixer_invoked'] is False
    assert tool['pdbfixer_constructed'] is True and tool['internal_dynamics']['observed_steps']==0
    assert tool['oxt_roles']==[{'residue':'A:2','role':'chain_terminus'}]
    assert tool['recovered_residues']==[] and record.templates==p['target_state']['templates']
    assert repair.validate_repair(data,derived,p,tool_settings=report['tool_settings'])[1]==report
    before={(a['resid'],a['name']):a['xyz'] for a in repair._parse(data)[2]}
    after={(a['resid'],a['name']):a['xyz'] for a in repair._parse(derived)[2]}
    assert all(after[k]==v for k,v in before.items())
    tampered=copy.deepcopy(report['tool_settings'])
    tampered['missing_atoms']['oxt_roles'][0]['role']='charged_fragment_end'
    with pytest.raises(PreparationError) as error:repair.validate_repair(data,derived,p,tool_settings=tampered)
    assert error.value.code=='REPAIR_TOOL_SETTINGS'


@pytest.mark.parametrize('defective',[False,True])
def test_native_stock_first_recovery_only_on_bad_additions(monkeypatch,defective):
    data=source_pdb(ring=True,missing={(2,n) for n in MISSING});p=plan(data)
    full=source_pdb(ring=True)
    if defective:full=repair._write_geometry(full,{('A:2','CD1'):(.91,0.,0.)})
    calls=fake_native(monkeypatch,data,full,sidechain_names=sorted(MISSING))
    derived,_,report=repair.execute_repair(data,p,authorization=ALLOW,adapter=repair.PDBFixerAdapter())
    tool=report['tool_settings']['missing_atoms']
    assert calls.count('stock_builder')==1
    assert calls.count('loaded_template')==int(defective)
    assert tool['recovered_residues']==(['A:2'] if defective else [])
    assert report['added_geometry']['status']=='passed_provisional_checks'
    assert repair.validate_repair(data,derived,p,tool_settings=report['tool_settings'])[1]==report
    broken=copy.deepcopy(report['tool_settings']);broken['missing_atoms']['pdbfixer_invoked']=False
    with pytest.raises(PreparationError) as error:repair.validate_repair(data,derived,p,tool_settings=broken)
    assert error.value.code=='REPAIR_TOOL_SETTINGS'


def test_direct_native_path_refuses_observed_movement(monkeypatch):
    data=source_pdb(missing={(2,'OXT')});p=plan(data)
    output=repair._write_geometry(data,{('A:2','CA'):(3.,0.,0.)})
    fake_native(monkeypatch,data,output,terminal=True)
    with pytest.raises(PreparationError) as error:
        repair.PDBFixerAdapter().prepare(data,additions=[['A:2','OXT']],authorization=ALLOW,plan=p,source_data=data)
    assert error.value.code=='REPAIR_COORDINATES'


def test_native_path_unrecoverable_missing_bridge_refuses_without_retry(monkeypatch):
    data=source_pdb(ring=True,missing={(2,'CD1')});p=plan(data)
    output=repair._write_geometry(source_pdb(ring=True),{('A:2','CD1'):(.91,0.,0.)})
    calls=fake_native(monkeypatch,data,output,sidechain_names=['CD1'])
    with pytest.raises(PreparationError,match='one observed attachment') as error:
        repair.execute_repair(data,p,authorization=ALLOW,adapter=repair.PDBFixerAdapter())
    assert error.value.code=='REPAIR_NEW_GEOMETRY'
    assert calls.count('stock_builder')==1 and calls.count('loaded_template')==1


def test_no_additions_does_not_invoke_adapter_and_v1_evidence_replays():
    data=source_pdb();p=plan(data)
    class Forbidden:
        def prepare(self,*a,**k):pytest.fail('No-addition route called repair adapter')
    derived,_,report=repair.execute_repair(data,p,authorization=ALLOW,adapter=Forbidden())
    assert report['added_atoms']==[] and derived==data
    assert 'added_geometry' not in report
    # v1 historical execution metadata remains exact, never relabeled as v2.
    source=source_pdb(missing={(2,'OXT')});p=plan(source)
    tool=repair._pdbfixer_settings('1.12.0','8.6.1');tool['detected_missing_segments']=False
    settings={'adapter':'residue-altloc-selection-v1','occupancy':'retained',
              'segment_policy':'reviewed charged ends; no modeling','missing_atoms':tool}
    _,old=repair.validate_repair(source,data,p,tool_settings=settings)
    assert old['tool_settings']==settings and 'added_geometry' not in old
    with pytest.raises(PreparationError):repair.validate_repair(source,data,p)


def test_fragment_and_chain_end_oxt_share_geometry_without_changing_model():
    data=source_pdb(missing={(2,'OXT')})
    rows=data.decode().splitlines(keepends=True);last=[]
    for a in repair._parse(data)[2]:
        last.append(line(a['serial']+10,a['name'],'ALA',int(a['resid'].split(':')[1])+2,
                         (a['xyz'][0]+20.,a['xyz'][1],a['xyz'][2])))
    source=(''.join(rows[:-1])+''.join(last)+'END\n').encode()
    segments=[['A:1','A:2'],['A:3','A:4']];diagnosis=repair.diagnose_receptor(source)
    decisions={}
    for i in diagnosis['issues']:
        decision={'disposition':'repair' if i['code']=='missing_atoms' else 'accept_unrepaired',
                  'reason':'Literal reviewed charged-fragment model'}
        if i['code']=='fragment_break':decision['treatment']='charged_fragment_ends'
        decisions[i['issue_id']]=decision
    target={'chains':['A'],'templates':dict(zip(('A:1','A:2','A:3','A:4'),('NALA','CALA','NALA','CALA'))),
        'termini':{'A':{'n':'charged','c':'charged'}},'disulfides':[],'ionization_confirmed':True}
    p=repair.create_repair_plan(source,site=None,decisions=decisions,target_state=target,
        segments=segments,reviewed_by='literal',review_reason='No biological-terminus claim')
    class Literal:
        def prepare(self,selected,**kw):
            coords={}
            for r,n in kw['additions']:
                coords[(r,n)]=oxt_position({a['name']:a['xyz'] for a in repair._parse(selected)[2] if a['resid']==r})
            return repair._write_geometry(selected,coords,new_oxt=True),{'adapter':'literal-exterior-fixture'}
    _,record,report=repair.execute_repair(source,p,authorization=ALLOW,adapter=Literal())
    assert [list(s) for s in record.segments]==segments
    assert report['added_geometry']['oxt_roles']==[
        {'residue':'A:2','role':'charged_fragment_end'},{'residue':'A:4','role':'chain_terminus'}]


def test_authorization_precedes_runtime_and_new_policy_does_not_change_plan_policy():
    data=source_pdb(missing={(2,'OXT')});p=plan(data)
    with pytest.raises(ExecutionNotAuthorizedError) as error:
        repair.PDBFixerAdapter().prepare(data,additions=[['A:2','OXT']],
            authorization=AuthorizationPolicy(),plan=p,source_data=data)
    assert getattr(error.value,'code',None)=='EXECUTION_NOT_AUTHORIZED'
    assert p['policy']['schema_id']=='aidd-receptor-repair-policy-v1'
    assert 'geometry_policy' not in p['policy']
