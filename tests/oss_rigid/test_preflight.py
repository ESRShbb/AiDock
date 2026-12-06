"""Retained public inputs: parsing and diagnosis only, never preparation."""
import hashlib
import importlib
import json
from pathlib import Path

import pytest

from aidd_docking.entry import preflight
from aidd_docking.entry.cli import main
from aidd_docking.preparation.contracts import PreparationError

FIXTURES = Path(__file__).parents[1] / 'fixtures' / 'cross_target'
pf = importlib.import_module('aidd_docking.entry.preflight')


@pytest.fixture(autouse=True)
def deny_execution(monkeypatch):
    from aidd_docking.core import process
    from aidd_docking.preparation.ligand import RDKitLigandAdapter
    from aidd_docking.preparation.meeko_adapter import MeekoLigandAdapter, MeekoReceptorAdapter
    from aidd_docking.preparation.repair import PDBFixerAdapter
    from aidd_docking.backends import vina_native
    from rdkit import Chem
    from rdkit.Chem import AllChem
    def denied(*args, **kwargs):
        pytest.fail('Preflight attempted execution/generation')
    monkeypatch.setattr(process.subprocess, 'Popen', denied)
    monkeypatch.setattr(vina_native, 'resolve_vina_executable', denied)
    monkeypatch.setattr(Chem, 'AddHs', denied)
    for adapter in (RDKitLigandAdapter, MeekoLigandAdapter, MeekoReceptorAdapter, PDBFixerAdapter):
        monkeypatch.setattr(adapter, 'prepare', denied)
    for name in ('EmbedMolecule', 'EmbedMultipleConfs', 'MMFFOptimizeMoleculeConfs'):
        monkeypatch.setattr(AllChem, name, denied)


def arguments(case):
    root = FIXTURES / case
    return dict(complex_pdb=root/'complex.pdb', authority_sdf=root/'authority_ideal.sdf',
                **json.loads((root/'selector.json').read_bytes()))


def findings(report, axis, code):
    return [f for f in report['findings'] if f['axis'] == axis and f['code'] == code]


def test_fixture_hashes():
    index = json.loads((FIXTURES/'INDEX.json').read_bytes())
    for case, files in index.items():
        for name, expected in files.items():
            data = (FIXTURES/case/name).read_bytes()
            assert hashlib.sha256(data).hexdigest() == expected['sha256']
            assert len(data) == expected['size_bytes']


def test_brd4_all_axes_despite_cosolvent():
    report = preflight(**arguments('BRD4'))
    assert report['schema_id'] == 'aidd-preflight-v1'
    assert report['exit_code'] == 2 and report['execution_authorized'] is False
    assert report['axes']['ligand']['status'] == 'PASS'
    assert report['axes']['ligand']['evidence']['ring_conformation']['pucker_sampling'] is False
    components = report['axes']['components']['evidence']['instances']
    edo = {r['instance'][1]: r for r in components if r['instance'][0] == 'A' and r['instance'][3] == 'EDO'}
    assert {'169','2','3','4'} <= set(edo)
    assert edo['169']['reference_min_angstrom'] == pytest.approx(3.74, abs=.02)
    missing = findings(report, 'receptor', 'missing_atoms')
    assert {'A:59','A:123'} <= {r for f in missing for r in f['evidence']['residues']}
    tied = [f for f in findings(report,'receptor','altloc') if f['evidence']['residues'] == ['A:42']]
    assert len(tied) == 1 and tied[0]['evidence']['evidence']['tie'] is True
    issues = report['axes']['receptor']['evidence']['diagnosis']['issues']
    assert {'A:77','A:125','A:136'} <= {r for i in issues if i['code'] == 'ionization' for r in i['residues']}
    assert report['axes']['raw_site']['status'] == 'PASS'
    assert report['axes']['map_reference']['status'] == 'PASS'


def test_eralpha_backbone_is_not_a_sidechain_choice():
    report = preflight(**arguments('ERalpha'))
    mapping = report['axes']['map_reference']
    assert mapping['status'] == 'PASS'
    rows = mapping['evidence']['mapping']
    assert len(rows) == 29
    assert len({r['pdb_serial'] for r in rows}) == 29
    original={int(l[6:11]):[float(l[a:b]) for a,b in ((30,38),(38,46),(46,54))]
              for l in Path(arguments('ERalpha')['complex_pdb']).read_text().splitlines()
              if l.startswith('HETATM') and l[21]=='A' and l[22:26].strip()=='600' and l[17:20]=='OHT'}
    assert max(abs(r['xyz'][axis]-original[r['pdb_serial']][axis]) for r in rows for axis in range(3))==0.0
    assert mapping['evidence']['source_chemical_key'] == mapping['evidence']['reference_chemical_key']
    assert 'STEREOZ' in mapping['evidence']['output_stereo'].values()
    assert mapping['evidence']['coordinate_generation'] is False and mapping['evidence']['fit'] is False
    backbone = findings(report,'receptor','REPAIR_BACKBONE')
    assert len(backbone) == 1 and backbone[0]['evidence']['residues'] == ['A:552']
    assert backbone[0]['decision'] == 'unsupported_use_another_method'
    assert {'C','CA','O'} <= set().union(*map(set,backbone[0]['evidence']['evidence']['by_altloc'].values()))
    assert len(findings(report,'receptor','missing_atoms')) == 11
    alt = findings(report,'site_bound_receptor','altloc')
    assert len(alt) == 4
    met = next(f['evidence'] for f in alt if f['evidence']['residues'] == ['A:522'])
    assert met['distance']['observed_ligand_min_angstrom'] == pytest.approx(5.05,abs=.02)
    assert sorted(v['occupancy'] for v in met['evidence']['candidates'].values()) == [.5,.5]


def test_menin_independent_cip_metal_link_and_raw_box():
    report = preflight(**arguments('menin'))
    cip = findings(report,'ligand','LIGAND_CIP_BUDGET')
    assert len(cip) == 1
    assert cip[0]['evidence']['max_recursive_iterations'] == 100000
    assert cip[0]['evidence']['native_message'] == 'Max Iterations Exceeded in CIP label calculation'
    metals = findings(report,'components','INTAKE_COMPONENT')
    assert {tuple(f['evidence']['instance']) for f in metals} >= {('A','602','','MG'),('A','603','','MG')}
    mg = next(f for f in metals if f['evidence']['instance'][1] == '602')
    assert mg['evidence']['reference_min_angstrom'] == pytest.approx(3.99,abs=.02)
    assert mg['decision'] == 'unsupported_use_another_method'
    assert any('LINK' in f['evidence'].get('record','') for f in findings(report,'connectivity','INTAKE_CONNECTIVITY'))
    assert max(report['axes']['raw_site']['evidence']['raw_size_angstrom']) == pytest.approx(30.725,abs=1e-8)
    assert findings(report,'raw_site','SITE_TOO_LARGE')
    for axis in ('map_reference','site_bound_receptor'):
        assert report['axes'][axis]['status'] == 'NOT_ASSESSED'
        assert 'LIGAND_CIP_BUDGET' in report['axes'][axis]['evidence']['upstream_codes']
    assert 'SITE_TOO_LARGE' in report['axes']['site_bound_receptor']['evidence']['upstream_codes']
    assert report['axes']['receptor']['status'] != 'NOT_ASSESSED'


def cli_args(case):
    a = arguments(case); r = a['reference']
    return ['preflight','--complex',str(a['complex_pdb']),'--authority-sdf',str(a['authority_sdf']),
            '--model',str(a['model']),'--chain','A','--reference-chain',r['chain'],
            '--reference-number',r['number'],'--reference-name',r['name']]


@pytest.mark.parametrize('output_format',['json','text'])
def test_cli_formats_and_no_side_effects(output_format,capsys,tmp_path,monkeypatch):
    args = arguments('ERalpha')
    for role in ('complex_pdb','authority_sdf'):
        dest = tmp_path/Path(args[role]).name
        dest.write_bytes(Path(args[role]).read_bytes()); dest.chmod(0o444); args[role] = dest
    before = {p.name:p.read_bytes() for p in tmp_path.iterdir()}
    original = pf.preflight
    # Invocation uses the actual API; only redirect the input paths to the
    # read-only fixture directory. No successful scientific result is mocked.
    monkeypatch.setattr(pf,'preflight',lambda **kwargs:original(**dict(kwargs,complex_pdb=args['complex_pdb'],authority_sdf=args['authority_sdf'])))
    assert main(cli_args('ERalpha')+['--format',output_format]) == 2
    out = capsys.readouterr()
    assert not out.err
    if output_format == 'json': assert json.loads(out.out)['schema_id'] == 'aidd-preflight-v1'
    else: assert out.out.startswith('aidd-preflight-v1:') and 'REPAIR_BACKBONE' in out.out
    assert before == {p.name:p.read_bytes() for p in tmp_path.iterdir()}


def test_cli_invocation_and_io_exit_one(capsys):
    assert main(['preflight']) == 1
    assert json.loads(capsys.readouterr().err)['exit_code'] == 1
    args = cli_args('BRD4'); args[2] = '/nonexistent/preflight.pdb'
    assert main(args) == 1
    assert json.loads(capsys.readouterr().err)['status'] == 'ERROR'


def test_malformed_connectivity_does_not_hide_geometry_or_receptor(tmp_path):
    args=arguments('ERalpha')
    path=tmp_path/'bad-connectivity.pdb'
    path.write_bytes(Path(args['complex_pdb']).read_bytes()+b'CONECT    1\n')
    report=preflight(**dict(args,complex_pdb=path))
    assert findings(report,'connectivity','INTAKE_CONNECTIVITY')
    assert report['axes']['raw_site']['status']=='PASS'
    assert findings(report,'receptor','REPAIR_BACKBONE')
    assert report['axes']['map_reference']['status']=='NOT_ASSESSED'
    assert 'INTAKE_CONNECTIVITY' in report['axes']['map_reference']['evidence']['upstream_codes']


def test_corrupt_authority_not_misreported_as_cip_budget(tmp_path):
    args=arguments('ERalpha');sdf=tmp_path/'corrupt.sdf'
    sdf.write_bytes(b'not an SDF\n')
    report=preflight(**dict(args,authority_sdf=sdf))
    assert findings(report,'ligand','SDF_RECORD_COUNT')
    assert not findings(report,'ligand','LIGAND_CIP_BUDGET')
    assert report['axes']['raw_site']['status']=='PASS'
    assert findings(report,'receptor','REPAIR_BACKBONE')


def test_no_blocker_is_advice_not_permission(tmp_path,monkeypatch):
    # Test-only diagnosis seam isolates the report's zero-blocker semantics;
    # other tests above execute the real parser/diagnosis/mapping contracts.
    pdb = tmp_path/'x.pdb'; sdf = tmp_path/'x.sdf'
    pdb.write_bytes(b'END\n'); sdf.write_bytes(b'placeholder')
    monkeypatch.setattr(pf,'scan_model',lambda *a: ([],[],[]))
    # A missing reference is NOT zero blockers, even with no chemistry issues.
    monkeypatch.setattr(pf,'inspect_ligand',lambda *a: (_ for _ in ()).throw(PreparationError('LIGAND_PARSE','test refusal')))
    report = preflight(pdb,model=1,chains=['A'],reference={'chain':'A','number':'5','insertion':'','name':'LIG'},authority_sdf=sdf)
    assert report['exit_code'] == 2 and report['execution_authorized'] is False
    clear = pf._finish(report['inputs'],1,['A'],report['selectors']['reference'],'',{'ligand':{'status':'PASS'}},[])
    assert clear['exit_code'] == 0 and clear['execution_authorized'] is False


@pytest.mark.parametrize('changes',[{'model':True},{'padding':5.9},{'padding':float('nan')},{'chains':['A','A']},{'reference_altloc':'AB'}])
def test_minimal_schema_rejects_ambiguous_input(changes):
    with pytest.raises(PreparationError): preflight(**dict(arguments('BRD4'),**changes))


def test_unlinked_other_chain_halide_blocks_ion_treatment_only(tmp_path):
    from test_connectivity import atom

    args = arguments('BRD4')
    source = Path(args['complex_pdb']).read_bytes()
    halide = atom(99980, 'I', 'IOD', 'B', 999, (100., 100., 100.), 'I', het=True)
    path = tmp_path/'external-ion.pdb'
    path.write_bytes(source + halide.encode())
    report = preflight(**dict(args, complex_pdb=path))
    ion, = [f for f in findings(report, 'components', 'INTAKE_COMPONENT')
            if f['evidence']['instance'] == ['B', '999', '', 'IOD']]
    assert ion['status'] == 'BLOCKED'
    assert ion['evidence']['classification'] == 'monovalent_ion'
    assert report['axes']['map_reference']['status'] == 'PASS'
