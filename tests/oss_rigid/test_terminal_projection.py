"""Author controls derived from public 3P5O; these are not native holdouts."""
import copy
from pathlib import Path

import pytest

from aidd_docking.core.digests import sha256_bytes
from aidd_docking.preparation.contracts import PreparationError
from aidd_docking.preparation.intake import select_complex
from aidd_docking.preparation.pocket import plan_pocket_preparation, resolve_site
from aidd_docking.preparation.projection import POLICY, project
from aidd_docking.preparation.receptor import expand_receptor_state
from aidd_docking.preparation.repair import _parse, diagnose_receptor
from aidd_docking.preparation.site import SiteDefinition

PUBLIC = Path(__file__).resolve().parents[1] / 'fixtures' / 'cross_target' / 'BRD4'
SELECTOR = {'model': 1, 'chains': ['A'], 'dry_receptor': True, 'exclude_residues': [],
            'reference': {'chain': 'A', 'number': '1', 'insertion': '', 'name': 'EAM'}, 'reference_altloc': ''}
OPTION = {'policy': POLICY, 'residue': 'A:168', 'reviewed_by': 'author software control',
          'role_evidence': 'Controlled perturbation of the observed C terminus of the public fixture',
          'assembly_evidence': 'No additional selected-model chain in this literal control',
          'component_evidence': 'Crystallization cosolvent records were removed in this derived fixture recipe'}
SITE = {'method': 'reference_ligand', 'frame_id': '3P5O-author-control', 'frame_source': 'Retained coordinates',
        'confirmed': True, 'padding': 6.0}


def derivative(*, residue='GLU', keep=('N',), change=None):
    rows = (PUBLIC/'complex.pdb').read_text().splitlines(keepends=True)
    edos = {int(row[6:11]) for row in rows if row.startswith('HETATM') and row[17:20]=='EDO'}
    output = []
    for row in rows:
        if row.startswith('HETATM') and row[17:20]=='EDO':
            continue
        if row.startswith('CONECT') and any(int(row[i:i+5]) in edos for i in range(6, len(row.rstrip()), 5)):
            continue
        if row.startswith(('ATOM  ', 'TER   ')) and row[21:27]=='A 168 ':
            if row.startswith('ATOM') and row[12:16].strip() not in keep:
                continue
            row = row[:17] + residue + row[20:]
        if row.startswith('SEQRES  10'):
            end = row.rindex('GLU')
            row = row[:end] + residue + row[end+3:]
        output.append(row)
    return ''.join(change(output) if change else output).encode()


def compiled(original, *, option=OPTION, selector=SELECTOR):
    data, preview, _, _, _ = select_complex(original, selector)
    _, residues, _, _, _ = _parse(data)
    overrides = {rid: {'HIS': 'HIE', 'CYS': 'CYS'}[row['name']]
                 for rid, row in residues.items() if row['name'] in {'HIS', 'CYS'}}
    declaration = {'source_sha256': sha256_bytes(data), 'chains': ['A'],
                   'termini': {'A': {'n': 'charged', 'c': 'charged'}}, 'disulfides': [],
                   'ionization_confirmed': True,
                   'template_policy': {'preset': 'standard_charged_v1', 'overrides': overrides}}
    state, _ = expand_receptor_state(data, declaration, segments=list(diagnose_receptor(data)['chains'].values()))
    reference = {'data': preview.decode(), 'format': 'pdb', 'frame_id': SITE['frame_id'],
                 'frame_source': SITE['frame_source']}
    repair = {'mode': 'pocket_aware', 'reason': 'Literal author test', 'altloc_choices': {'A:42': 'A', 'A:43': 'A', 'A:103': 'A', 'A:161': 'A'}}
    if option is not None:
        repair['projection'] = {'option': option, 'source_sha256': sha256_bytes(original), 'selector': selector}
    intent = resolve_site(data, SITE, reference=reference, preparation=repair)
    return data, intent, state


@pytest.mark.parametrize('stub', ['PRO', 'GLU'])
def test_opt_in_never_calls_a_builder(monkeypatch, stub):
    from aidd_docking.preparation import repair, modeling
    def denied(*args, **kwargs):
        pytest.fail('Read-only projection or replay attempted placement or reconstruction')
    monkeypatch.setattr(repair, 'execute_repair', denied)
    monkeypatch.setattr(repair.PDBFixerAdapter, 'prepare', denied)
    monkeypatch.setattr(modeling, 'execute_model_repair', denied)
    original = derivative(residue=stub)
    data, intent, state = compiled(original)
    result = plan_pocket_preparation(data, intent, state, original=original)
    assert result['blockers'] == []
    trace = result['projection']
    assert trace['omitted'][0]['resname'] == stub and trace['omitted'][0]['name'] == 'N'
    assert trace['endpoint']['residue'] == 'A:167' and trace['endpoint']['template'] == 'CGLU'
    assert trace['endpoint']['sidechain_charge'] == -1
    plan = result['repair_plan']
    assert plan['schema_id'] == 'aidd-receptor-repair-plan-v1'
    assert plan['segments'][0][-1] == 'A:167' and state['templates']['A:168'] == 'C'+stub
    assert {('A:167', 'OXT'), ('A:59', 'CG'), ('A:123', 'CD')} <= {
        (r['residues'][0], r['atom_name']) for r in result['issues'] if 'atom_name' in r}
    assert _parse(data)[1]['A:168']['atoms'][0]['serial'] == trace['omitted'][0]['serial']
    assert plan['site']['box_center'] == intent['site']['center']
    assert plan_pocket_preparation(data, intent, state, original=original) == result


@pytest.mark.parametrize('mask', [('N', 'CA'), ('N','CA','C','O','CB','CG','CD','OE1','OE2'),
                                  ('N','CA','C','O','CB','CG','CD','OE1','OE2','OXT')])
def test_other_masks_refuse_and_legacy_is_unchanged(mask):
    original = derivative(keep=mask)
    data, intent, state = compiled(original)
    assert plan_pocket_preparation(data, intent, state, original=original)['blockers'][0]['code'] == 'PROJECTION_MASK'
    data, intent, state = compiled(original, option=None)
    legacy = plan_pocket_preparation(data, intent, state)
    assert 'projection' not in legacy
    if 'O' in mask:
        assert legacy['blockers'] == []
        assert legacy['repair_plan']['segments'][0][-1] == 'A:168'
    else:
        assert legacy['blockers'][0]['code'] == 'REPAIR_BACKBONE'


@pytest.mark.parametrize(('change','option','code'), [
    (lambda rows: [r for r in rows if not r.startswith('SEQRES  10')], OPTION, 'PROJECTION_BOUNDARY'),
    (None, dict(OPTION, residue='A:167'), 'PROJECTION_BOUNDARY'),
    (lambda rows: [r for r in rows if not (r.startswith('ATOM') and r[21:27]=='A 167 ' and r[12:16].strip()=='OE2')],
     OPTION, 'PROJECTION_ENDPOINT'),
    (lambda rows: rows + ['LINK                                      OTHER CHAIN\n'], OPTION, 'PROJECTION_COMPONENT'),
    (lambda rows: rows + [next(r for r in rows if r.startswith('ATOM') and r[21:27]=='A 168 ')[:6] +
                         ' 9999' + next(r for r in rows if r.startswith('ATOM') and r[21:27]=='A 168 ')[11:21] +
                         'B' + next(r for r in rows if r.startswith('ATOM') and r[21:27]=='A 168 ')[22:]], OPTION, 'PROJECTION_INTERFACE'),
])
def test_ineligible_original_context(change, option, code):
    original = derivative(change=change)
    data, intent, state = compiled(original, option=option)
    result = plan_pocket_preparation(data, intent, state, original=original)
    assert result['blockers'][0]['code'] == code
    assert result['repair_plan'] is None


def test_original_and_site_binding():
    original = derivative()
    data, intent, state = compiled(original)
    assert plan_pocket_preparation(data, intent, state, original=original+b'\n')['blockers'][0]['code'] == 'PROJECTION_SOURCE'
    altered = copy.deepcopy(intent)
    altered['site']['center'][0] += .375
    assert plan_pocket_preparation(data, altered, state, original=original)['blockers'][0]['code'] == 'SITE_INTENT_CHANGED'
    site = SiteDefinition.from_dict(intent['site'])
    from dataclasses import replace
    with pytest.raises(PreparationError) as error:
        project(data, original, intent['preparation']['projection'],
                replace(site, source='explicit', padding=None, raw_size=None, expanded_axes=(), center=(site.center[0], site.center[1]-18, site.center[2]+10)), state)
    assert error.value.code == 'PROJECTION_CLEARANCE'
