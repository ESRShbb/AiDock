"""Projection disclosures and downstream readback of retained native intake."""
from dataclasses import replace
import json
import os
from pathlib import Path

import pytest

from aidd_docking.core.digests import sha256_bytes
from aidd_docking.entry._io import EntryError
from aidd_docking.preparation.contracts import digest
from aidd_docking.preparation.projection import POLICY
from aidd_docking.presentation._inputs import checked_projection


def projection_receipts():
    def ref(kind, value):
        return dict(kind=kind, sha256=value * 64, size_bytes=1)

    original = ref('original_complex_pdb', 'a')
    selected = ref('receptor_source_pdb', 'b')
    scoring = ref('receptor_pdbqt', 'c')
    mapping = ref('receptor_projection_map', 'd')
    selector = {'model': 1}
    option = {'policy': POLICY}
    intent = dict(option=option, source_sha256=original['sha256'], selector=selector)
    request = dict(original_complex=original, receptor=selected,
                   site_intent={'preparation': {'projection': intent}})
    note = 'Reviewed terminal stub omission.'
    declaration = dict(policy=POLICY, review=option, original_sha256=original['sha256'],
                       selectors=selector, selected_sha256=selected['sha256'], note=note)
    proof = dict(policy=POLICY, scoring_pdb_sha256='e'*64, scoring_pdbqt_sha256=scoring['sha256'],
                 map_sha256=mapping['sha256'], note=note)
    outputs = [original, selected, scoring, mapping]
    manifest = dict(request=request, request_digest=digest(request), outputs=outputs,
                    site_preparation={'projection': declaration}, receptor_projection=proof, warnings=[note])
    provenance = dict(request_digest=digest(request), receptor_projection=proof.copy(), warnings=[note],
                      inputs=[dict(row, role='preparation:'+row['kind']) for row in outputs])
    return provenance, manifest


@pytest.mark.parametrize('change', ('missing_receipt', 'forged_receipt', 'without_intent', 'bad_original',
                                   'bad_map', 'add_selection', 'drop_warning', 'no_decision', None))
def test_projection_retains_strict_disclosure_and_artifact_bindings(change):
    provenance, manifest = projection_receipts()
    request = manifest['request']
    if change == 'missing_receipt':
        del manifest['receptor_projection']
        del provenance['receptor_projection']
    elif change == 'forged_receipt':
        provenance['receptor_projection']['note'] = 'False'
    elif change == 'without_intent':
        request['site_intent']['preparation'].clear()
    elif change == 'bad_original':
        provenance['inputs'][0]['size_bytes'] += 1
    elif change == 'bad_map':
        provenance['inputs'][-1]['sha256'] = 'f'*64
    elif change == 'add_selection':
        request['connectivity_selection'] = {'model': 1}
    elif change == 'drop_warning':
        manifest['warnings'].clear()
    elif change == 'no_decision':
        manifest['site_preparation'].clear()
    manifest['request_digest'] = provenance['request_digest'] = digest(request)
    if change is None:
        assert checked_projection(provenance, manifest, 'e'*64) == manifest['receptor_projection']
    else:
        with pytest.raises(EntryError) as caught:
            checked_projection(provenance, manifest, 'e'*64)
        assert caught.value.code == 'PRESENT_PROJECTION'


def test_orphan_projection_artifact_still_blocks_ordinary_presentation():
    with pytest.raises(EntryError, match='Projection intent'):
        checked_projection({'inputs': [{'role': 'preparation:receptor_projection_map'}]}, {}, 'e'*64)


def deliver_synthetic_pose(case, output):
    """Real checked delivery of a manufactured pose, with zero backend activity."""
    from aidd_docking.backends.vina import render_vina_config
    from aidd_docking.backends.vina_native import validate_vina_output
    from aidd_docking.core.artifacts import ArtifactRef
    from aidd_docking.core.authorization import AuthorizationPolicy
    from aidd_docking.entry._io import encode
    from aidd_docking.entry.stages import Executed, Prepared, artifact, bind_stage, deliver_stage
    from aidd_docking.preparation.contracts import ReadyPair

    prep = case/'staging'
    payload = json.loads((case/'ready-pair.json').read_bytes())
    payload['artifacts'] = tuple(ArtifactRef.from_dict(item) for item in payload['artifacts'])
    pair = ReadyPair(**payload)
    cfg = json.loads((prep/'config.effective.json').read_bytes())
    manifest = pair.checked_manifest(root=prep)
    assert manifest['connectivity_selection']['scoring_selection'] and manifest['receptor_disulfides']
    bound = bind_stage(Prepared(pair, prep), config=cfg, run_dir=prep)
    expected = bound.expected_job
    site = bound.job.site_record

    run = output/'synthetic-wire'
    results = run/'results'
    results.mkdir(parents=True)
    refs = {item.kind: item for item in pair.artifacts}
    inputs = {}
    for role in ('ligand', 'receptor'):
        ref = refs[role+'_pdbqt']
        name = role+'.pdbqt'
        (run/name).write_bytes((prep/ref.relative_path).read_bytes())
        inputs[role] = dict(artifact=ref.to_dict(), snapshot=name, sha256=ref.sha256)
    ligand = (run/'ligand.pdbqt').read_bytes()
    pose = b'MODEL 1\nREMARK VINA RESULT: -1.0 0.0 0.0\n'+ligand+b'ENDMDL\n'
    (results/'vina_out.pdbqt').write_bytes(pose)
    native = replace(expected, receptor_pdbqt='receptor.pdbqt', ligand_pdbqt='ligand.pdbqt', output_dir='results')
    config = render_vina_config(native, seed=expected.seed).encode()
    (results/'vina_config.txt').write_bytes(config)
    (run/'site_handoff.json').write_bytes(encode(site))
    (run/'expected_job.json').write_bytes(encode(expected.to_dict()))
    qc = validate_vina_output(pose, ligand, expected)
    assert qc['ok'], qc
    executable = '/synthetic-no-vina-process'
    argv = [executable, '--config', 'results/vina_config.txt', '--out', 'results/vina_out.pdbqt']
    execution = dict(schema_id='aidd-native-vina-execution-v1', job=expected.to_dict(),
                     expected_job=expected.to_dict(), executable=dict(version='1.2.7', path=executable),
                     argv=argv, spawn=dict(argv=argv, returncode=0, timed_out=False, violation=None),
                     docking_spawn_attempts=1, probe_spawn_attempts=1, status='completed',
                     process_completed=True, qc=qc, output_qc_pass=qc['ok'],
                     site_handoff_digest=site['self_digest'], config_sha256=sha256_bytes(config),
                     pose_sha256=sha256_bytes(pose), inputs=inputs)
    (run/'README.txt').write_text('Synthetic test wire. Zero Vina starts and zero probes.\n')
    (run/'execution.json').write_bytes(encode(execution))
    ref = artifact(run/'execution.json', 'execution.json', 'native_execution')
    deliver_stage(bound, Executed(run, ref, execution), config=cfg,
                  authorization=AuthorizationPolicy(allow_execute=True), run_dir=output)
    return prep/'preparation/receptor_derived.pdb', manifest


def test_native_complex_intake_disulfides_end_to_end(tmp_path, monkeypatch):
    # The author/reviewer supplies the isolated native control and its ready
    # receipt. Keep raw prepared structures out of the distribution fixtures.
    location = os.getenv('AIDOCK_NATIVE_COMPLEX_CASE')
    if not location:
        pytest.skip('Set AIDOCK_NATIVE_COMPLEX_CASE to a retained native 1CRN complex-intake control')
    from aidd_docking.presentation import export_complexes, present
    from aidd_docking.presentation.figure import build_packet
    from aidd_docking.presentation._pymol_worker import binding_checks

    if not os.getenv('AIDOCK_NATIVE_PROLIF'):
        # Exercise the actual consumers and template graph without optional
        # provider import-time warnings. Real ProLIF runs in a separate lane.
        from aidd_docking.review import prolif_provider
        from aidd_docking.review.claims import StageEvidence

        class TemplateOnly:
            def assess_interactions(self, bundle, *, root_dir):
                prep = json.loads((root_dir/'preparation_manifest.json').read_bytes())
                _, topology = prolif_provider.template_resource(prep)
                return StageEvidence('interaction', 'NOT_ASSESSED', None,
                                     ('Synthetic pose control',),
                                     {'topology': topology, 'events': [], 'assessed_types': []})

        monkeypatch.setattr(prolif_provider, 'ProLIFProvider', TemplateOnly)

    receptor, manifest = deliver_synthetic_pose(Path(location), tmp_path)
    bundle = tmp_path/'results'
    provenance = json.loads((bundle/'provenance.json').read_bytes())
    assert 'receptor_projection' not in provenance
    assert provenance['receptor_disulfides'] == manifest['receptor_disulfides']
    assert export_complexes(bundle, receptor, tmp_path/'complexes.pdb')['pose_count'] == 1
    visual = tmp_path/'presentation'
    assert present(bundle, receptor, visual)['pose_count'] == 1
    packet = build_packet(visual, {'rank': 1})
    binding_checks(packet)
    assert packet['receptor_projection'] is None
    sulfurs = {a['resid']: a['serial'] for a in packet['atoms'] if a['name'] == 'SG'}
    expected = {frozenset(sulfurs[e['residue']] for e in pair['endpoints'])
                for pair in manifest['receptor_disulfides']['pairs']}
    edges = {frozenset((e['a'], e['b'])) for e in packet['receptor_edges'] if e['order'] == 1}
    assert len(expected) == 3 and expected <= edges
    bad = dict(provenance, receptor_projection={})
    with pytest.raises(EntryError, match='omission disclosure'):
        checked_projection(bad, manifest, sha256_bytes(receptor.read_bytes()))


def test_meeko_empty_h_parent_is_allowed_only_as_an_empty_parent_inventory():
    from aidd_docking.results._chemistry import check_pose_remarks, remarks
    from aidd_docking.results.contracts import ResultDeliveryError

    empty = 'REMARK H PARENT\n'
    assert remarks(empty)['h_parent'] == {}
    with pytest.raises(ValueError, match='conflicts'):
        remarks(empty + 'REMARK H PARENT 1 2\n')
    assert remarks('REMARK H PARENT 1 2\nREMARK H PARENT 3 4\n')['h_parent'] == {2: 1, 4: 3}
    with pytest.raises(ValueError, match='Malformed'):
        remarks('REMARK INDEX MAP\n')
    with pytest.raises(ResultDeliveryError, match='contradict'):
        check_pose_remarks(empty, remarks('REMARK H PARENT 1 2\n'))


@pytest.mark.parametrize('tamper', ('drop_selection', 'wrong_source', 'wrong_selectors', 'receipt', None))
def test_bound_connectivity_receipt_does_not_imply_projection(tamper):
    provenance, manifest = projection_receipts()
    request = manifest['request']
    request['site_intent'] = {'preparation': {'mode': 'pocket_aware'}}
    request['connectivity_selection'] = selectors = {'model': 1, 'chains': ['A']}
    manifest.pop('receptor_projection')
    provenance.pop('receptor_projection')
    manifest.pop('site_preparation')
    manifest['outputs'].pop()
    provenance['inputs'].pop()
    manifest['connectivity_selection'] = {
        'schema_id': 'aidd-complex-intake-v1', 'selectors': selectors,
        'source_sha256': request['original_complex']['sha256'], 'receptor_sha256': request['receptor']['sha256'],
        'scoring_selection': {'omitted_instances': []},
    }
    manifest['receptor_disulfides'] = provenance['receptor_disulfides'] = {'pairs': [['A:3', 'A:32']]}
    manifest['request_digest'] = provenance['request_digest'] = digest(request)
    if tamper == 'drop_selection':
        del manifest['connectivity_selection']
    elif tamper == 'wrong_source':
        manifest['connectivity_selection']['source_sha256'] = 'f'*64
    elif tamper == 'wrong_selectors':
        manifest['connectivity_selection']['selectors'] = {'model': 2}
    elif tamper == 'receipt':
        provenance['receptor_disulfides'] = {'pairs': []}
    if tamper is None:
        assert checked_projection(provenance, manifest, 'e'*64) is None
    else:
        with pytest.raises(EntryError, match='omission disclosure'):
            checked_projection(provenance, manifest, 'e'*64)
