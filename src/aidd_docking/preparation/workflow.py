"""Request-local preparation transaction and explicit checked BackendJob handoff.

Isolation/hash principles adapted from tools/rigid_validation/prepare_pdbqt.py;
no study manifest, Git runtime dependency, parent imports or implicit docking.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
import ctypes
import errno
import importlib.metadata
import json
import os
from pathlib import Path
import sys
import tempfile
from typing import Any

from aidd_docking.core.artifacts import ArtifactRef, validate_relative_path
from aidd_docking.core.authorization import AuthorizationPolicy, require_execute_authorized
from aidd_docking.core.contracts import FailureRecord
from aidd_docking.core.digests import sha256_bytes
from aidd_docking.core.errors import ExecutionNotAuthorizedError
from .contracts import GenerationPolicy, Inspection, PreparationError, PreparationRequest, PreparationResult, ReadyPair, digest, json_value
from .ligand import inspect_ligand, compare_identity, coordinate_error
from .receptor import inspect_receptor
from .meeko_adapter import ligand_mapping, receptor_mapping, receptor_name_swaps
from .repair import validate_repair_plan, execute_repair, validate_repair
from .projection import Projection, projection_report
from ._meeko_disulfides import NATIVE_ARTIFACT, check_disulfide_evidence


@dataclass(frozen=True)
class PreparationAdapters:
    ligand: Any
    ligand_pdbqt: Any
    receptor: Any
    receptor_repair: Any = None


def safe_path(root, relative):
    validate_relative_path(relative)
    root = Path(root).absolute()
    if not root.is_dir():
        raise PreparationError('ROOT_INVALID', 'Execution root must be an existing directory')
    path = root / relative
    for candidate in (path, *path.parents):
        if candidate.is_symlink():
            raise PreparationError('PATH_SYMLINK', 'Symlinks/ancestor symlinks are not allowed')
    if not path.resolve().is_relative_to(root.resolve()):
        raise PreparationError('PATH_ESCAPE', 'Artifact escapes execution root')
    return path


def checked_bytes(ref: ArtifactRef, root):
    path = safe_path(root, ref.relative_path)
    if not path.is_file():
        raise PreparationError('ARTIFACT_MISSING', f'Missing regular file: {ref.relative_path}')
    data = path.read_bytes()
    if len(data)!=ref.size_bytes or sha256_bytes(data)!=ref.sha256:
        raise PreparationError('ARTIFACT_CHANGED', f'Artifact bytes/size changed: {ref.relative_path}')
    return data


def file_ref(path, relative, *, kind=None):
    data=path.read_bytes()
    media = 'application/json' if path.suffix=='.json' else 'chemical/x-mdl-sdfile' if path.suffix=='.sdf' else 'text/plain'
    return ArtifactRef(kind=kind or path.name.replace('.','_'), relative_path=relative, sha256=sha256_bytes(data),
                       size_bytes=len(data), media_type=media, producer='aidd_docking.preparation',
                       schema_id='aidd-preparation-v1' if path.name=='preparation_manifest.json' else None)


def _inspect(request, root):
    if type(request) is not PreparationRequest:
        raise PreparationError('REQUEST_INVALID', 'Use a preparation-local PreparationRequest')
    request.request_digest
    destination=safe_path(root, request.output_dir)
    if destination.exists():
        raise PreparationError('OUTPUT_EXISTS', 'Destination already exists; use a fresh relative directory')
    refs=[ref for ref in (request.receptor, request.ligand, request.original_complex) if ref is not None]
    sources = [safe_path(root,r.relative_path) for r in refs]
    for path in sources:
        if path==destination or path.is_relative_to(destination) or destination.is_relative_to(path):
            raise PreparationError('OUTPUT_ALIAS', 'Output must not alias an input')
    receptor_data=checked_bytes(request.receptor,root)
    original = checked_bytes(request.original_complex, root) if request.original_complex else None
    treatment = _receptor_inputs(request, receptor_data, original)
    ligand_data=checked_bytes(request.ligand,root) if request.ligand else request.smiles.encode('utf-8')
    if request.receptor_state.get('source_sha256')!=request.receptor.sha256:
        raise PreparationError('RECEPTOR_STATE_DIGEST', 'Receptor state declaration must bind the exact source digest')
    state=request.ligand_state
    if (not {'source_sha256','state_id','confirmed','stereo'}<=set(state)<= {'source_sha256','state_id','confirmed','stereo','stereo_method'} or state.get('source_sha256')!=sha256_bytes(ligand_data)
        or state.get('state_id')!=request.ligand_state_id or state.get('confirmed') is not True or type(state.get('stereo')) is not dict
        or ('stereo_method' in state and state['stereo_method'] not in ('rdkit_accurate_cip_v1','rdkit_legacy_cip_v1'))):
        raise PreparationError('LIGAND_STATE', 'Bind source digest, state ID, confirmed=true and complete stereo declaration')
    receptor=(validate_repair_plan(treatment.data,request.receptor_plan,state=treatment.state)
              if request.receptor_plan is not None else inspect_receptor(receptor_data,request.receptor_state))
    ligand=inspect_ligand(ligand_data,request.source_intent,declared_stereo=state['stereo'],declared_stereo_method=state.get('stereo_method'))
    return receptor,ligand


def inspect_preparation(request, *, root):
    """Pure file/hash/chemical diagnosis; no scientific adapters or output writes."""
    request_digest=''
    try:
        if type(request) is PreparationRequest:
            request_digest=request.request_digest
        receptor,ligand=_inspect(request,root)
        return Inspection(request_digest,'inspected',ligand_route='preserve' if request.source_intent=='sdf_3d_trusted' else 'generate',
                          receptor_record=None if request.receptor_plan is not None else receptor,ligand_record=ligand,
                          receptor_diagnosis=receptor if request.receptor_plan is not None else None)
    except Exception as exc:
        code=exc.code if isinstance(exc,PreparationError) else 'INSPECTION_INVALID'
        return Inspection(request_digest,'blocked',(FailureRecord(code=code,message=str(exc) or type(exc).__name__),))


def _write_new(path, data):
    try:
        with path.open('xb') as stream:
            stream.write(data)
    except FileExistsError as exc:
        raise PreparationError('ATTEMPT_COLLISION', 'Refusing a preexisting/symlinked output in the owned attempt',blocked=False) from exc


def _write_json(path, payload):
    _write_new(path, (json.dumps(json_value(payload),indent=2,sort_keys=True,allow_nan=False)+'\n').encode('utf-8'))


def publish_no_replace(source: Path, destination: Path):
    """Atomic directory publication that refuses even a concurrent empty target.

    No rename()/replace() fallback: POSIX rename alone can replace empty dirs.
    """
    libc=ctypes.CDLL(None,use_errno=True)
    if sys.platform=='darwin':
        function=libc.renamex_np
        function.argtypes=[ctypes.c_char_p,ctypes.c_char_p,ctypes.c_uint]
        arguments=(os.fsencode(source),os.fsencode(destination),4)  # RENAME_EXCL
    elif sys.platform.startswith('linux') and hasattr(libc,'renameat2'):
        function=libc.renameat2
        function.argtypes=[ctypes.c_int,ctypes.c_char_p,ctypes.c_int,ctypes.c_char_p,ctypes.c_uint]
        arguments=(-100,os.fsencode(source),-100,os.fsencode(destination),1)  # RENAME_NOREPLACE
    else:
        raise PreparationError('PUBLICATION_UNSUPPORTED','Atomic no-replace publication is unavailable on this platform')
    function.restype=ctypes.c_int
    if function(*arguments)!=0:
        number=ctypes.get_errno()
        if number in (errno.EEXIST,errno.ENOTEMPTY):
            raise PreparationError('OUTPUT_EXISTS','Destination appeared concurrently; preserved without overwrite',blocked=False)
        raise OSError(number,os.strerror(number))


def _request_from_snapshot(payload):
    """Validate the local request shape without parsing/preparing molecules."""
    fields=set(PreparationRequest.__dataclass_fields__)
    if (type(payload) is not dict or not fields-{'receptor_plan','site_intent','original_complex','connectivity_selection'} <= set(payload)
        or not set(payload) <= fields):
        raise PreparationError('MANIFEST_INVALID', 'Manifest request fields are incomplete or unexpected')
    values = dict(payload)
    values['receptor'] = ArtifactRef.from_dict(values['receptor'])
    values['ligand'] = ArtifactRef.from_dict(values['ligand']) if values['ligand'] is not None else None
    if 'original_complex' in values:
        values['original_complex'] = ArtifactRef.from_dict(values['original_complex'])
    values['generation'] = GenerationPolicy(**values['generation'])
    return PreparationRequest(**values)


def _source_agreement(request, receptor_data, ligand_data):
    """Raw output copies bind input refs/state declarations, not current input paths."""
    receptor_hash, ligand_hash = sha256_bytes(receptor_data), sha256_bytes(ligand_data)
    if (receptor_hash != request.receptor.sha256 or len(receptor_data) != request.receptor.size_bytes or
        request.receptor_state.get('source_sha256') != receptor_hash):
        raise PreparationError('PAIR_SOURCE_MISMATCH', 'Raw receptor, input reference and state digest disagree')
    if request.ligand is not None:
        if ligand_hash != request.ligand.sha256 or len(ligand_data) != request.ligand.size_bytes:
            raise PreparationError('PAIR_SOURCE_MISMATCH', 'Raw ligand copy and input reference disagree')
    elif ligand_data != request.smiles.encode('utf-8'):
        raise PreparationError('PAIR_SOURCE_MISMATCH', 'SMILES source must retain the exact request UTF-8 bytes')
    state = request.ligand_state
    if (not {'source_sha256','state_id','confirmed','stereo'}<=set(state)<= {'source_sha256','state_id','confirmed','stereo','stereo_method'} or
        state.get('source_sha256') != ligand_hash or state.get('state_id') != request.ligand_state_id or
        state.get('confirmed') is not True or type(state.get('stereo')) is not dict
        or ('stereo_method' in state and state['stereo_method'] not in ('rdkit_accurate_cip_v1','rdkit_legacy_cip_v1'))):
        raise PreparationError('PAIR_SOURCE_MISMATCH', 'Raw ligand, explicit state and source digest disagree')
    return {'receptor': receptor_hash, 'ligand': ligand_hash}


def _diagnose_retained_sources(request, receptor_data, ligand_data, treatment):
    """Read-only state diagnosis; completed bundles need no fresh destination."""
    try:
        record = None
        if request.receptor_plan is not None:
            validate_repair_plan(treatment.data,request.receptor_plan,state=treatment.state)
        else:
            record = inspect_receptor(receptor_data, request.receptor_state)
        inspect_ligand(ligand_data, request.source_intent,
                       declared_stereo=request.ligand_state['stereo'],declared_stereo_method=request.ligand_state.get('stereo_method'))
        return record
    except PreparationError as exc:
        if exc.code in ('DEPENDENCY_MISSING', 'DEPENDENCY_VERSION'):
            raise
        raise PreparationError('PAIR_STATE_INVALID',
                               f'Retained source/state diagnosis refused: {exc.code}: {exc}') from exc
    except (ValueError, TypeError, KeyError, AttributeError) as exc:
        raise PreparationError('PAIR_STATE_INVALID', f'Malformed retained source/state: {exc}') from exc


def _expected_source_identifiers(request):
    """Expected identifiers only; this never reads or certifies raw source copies."""
    return {'receptor': request.receptor.sha256,
            'ligand': request.ligand.sha256 if request.ligand is not None else sha256_bytes(request.smiles.encode('utf-8'))}


def _policy_payload(request):
    payload={'generation':request.to_dict()['generation'],'receptor_state':request.receptor_state,'ligand_state':request.ligand_state}
    if request.receptor_plan is not None:
        payload['receptor_plan']=request.receptor_plan
    if request.site_intent is not None:
        payload['site_intent']=request.site_intent
    return payload


def _unobserved_evidence(request, record, mapping):
    from .occupancy import mapped_unobserved_model
    from .repair import _site
    site=_site(request.receptor_plan['site']) if request.receptor_plan is not None else None
    return mapped_unobserved_model(record,mapping,source_sha256=request.receptor.sha256,site=site)


def _check_adapter_unobserved(record, mapping, adapter_record):
    from .occupancy import adapter_model_evidence
    if ('unobserved_model_preservation' in adapter_record and
        adapter_record['unobserved_model_preservation']!=adapter_model_evidence(record,mapping)):
        raise PreparationError('PAIR_UNOBSERVED_MODEL','Adapter unobserved-model claim differs from checked source/map evidence',blocked=False)


@dataclass(frozen=True)
class _ReceptorInputs:
    data: bytes
    state: dict
    intent: dict | None
    decisions: dict | None = None
    projection: Projection | None = None
    connectivity_selection: dict | None = None


def _receptor_inputs(request, data, original=None):
    from .pocket import plan_pocket_preparation, projected_preparation
    intent = request.site_intent
    state = request.receptor_state
    if intent is None:
        return _ReceptorInputs(data, state, None)
    projection = None
    mode = intent['preparation']['mode']
    expansion = intent.get('state_expansion')
    selection = None
    if request.connectivity_selection is not None:
        from .intake import select_complex
        if original is None or len(original) != request.original_complex.size_bytes or sha256_bytes(original) != request.original_complex.sha256:
            raise PreparationError('CONNECTIVITY_SOURCE', 'Original complex does not match the bound bytes.')
        selected, _, _, _, selection = select_complex(original, request.connectivity_selection)
        if selected != data or 'scoring_selection' not in selection:
            raise PreparationError('CONNECTIVITY_SOURCE', 'Original complex and selectors do not reproduce the retained disulfide selection.')
        result = plan_pocket_preparation(data, intent, state)
    elif request.original_complex is not None:
        ref = request.original_complex
        if original is None or len(original) != ref.size_bytes or sha256_bytes(original) != ref.sha256:
            raise PreparationError('PROJECTION_SOURCE', 'Original complex copy disagrees with its request reference')
        result, projection, intent = projected_preparation(data, intent, state, original)
        data, state = projection.data, projection.state
    else:
        result = plan_pocket_preparation(data, intent, state)
    if expansion is not None and projection is None:
        from .receptor import validate_state_expansion
        from .repair import diagnose_receptor
        segments=(request.receptor_plan.get('segments') if request.receptor_plan is not None
                  else list(diagnose_receptor(data)['chains'].values()))
        validate_state_expansion(data,expansion,state=request.receptor_state,segments=segments)
    if result['blockers']:
        first=result['blockers'][0]
        raise PreparationError(first['code'],first['message'],stage='site_preparation')
    if mode=='strict' and request.receptor_plan is not None or mode=='approved_plan' and request.receptor_plan is None:
        raise PreparationError('SITE_PREPARATION_CHANGED','Actual repair route contradicts site-bound strict/approved-plan declaration')
    if mode=='pocket_aware':
        if digest({'plan':request.receptor_plan})!=digest({'plan':result['repair_plan']}):
            raise PreparationError('SITE_PREPARATION_CHANGED','Actual atom/endpoint plan differs from site-bound decisions')
    if request.receptor_plan is not None:
        from .pocket import site_context
        if request.receptor_plan.get('schema_id')!='aidd-receptor-repair-plan-v1':
            raise PreparationError('SITE_PREPARATION_UNSUPPORTED','Site-first preparation supports existing atom-only v1 plans, not loop generation')
        if request.receptor_plan.get('site')!=site_context(data,intent).to_dict():
            raise PreparationError('SITE_PREPARATION_CHANGED','Repair plan must use the same source-bound site context')
    return _ReceptorInputs(data, state, intent, result, projection, selection)


def _projection_summary(report, map_sha256):
    return {key: report[key] for key in ('policy', 'scoring_pdb_sha256', 'scoring_pdbqt_sha256', 'note')} | {
        'map_sha256': map_sha256}


def _site_frame(treatment, request, record, pdbqt, mapping):
    from .pocket import check_site_frame
    frame = check_site_frame(treatment.data, treatment.intent, record, plan=request.receptor_plan,
                             pdbqt=pdbqt, mapping=mapping)
    if treatment.projection:
        frame['selected_observation_sha256'] = request.receptor.sha256
        frame['selected_site_intent_digest'] = request.site_intent['self_digest']
    return frame


def read_checked_manifest(pair, root, *, site_handoff=None, expected_job=None):
    """Return canonical provenance, or a separately digest-checked site view.

    Hashes check bytes and internal binding, not external authenticity. Rehashed
    inconsistent objects must also fail; original input paths need not be present
    when a complete output bundle is transported to a different execution root.
    """
    try:
        if not isinstance(pair, ReadyPair) or not pair.artifacts or any(not isinstance(a, ArtifactRef) for a in pair.artifacts):
            raise PreparationError('PAIR_INVALID', 'Use a checked ReadyPair with core artifact references')
        by_kind = {a.kind: a for a in pair.artifacts}
        if len(by_kind) != len(pair.artifacts) or len({a.relative_path for a in pair.artifacts}) != len(pair.artifacts):
            raise PreparationError('PAIR_INCOMPLETE', 'Duplicate output kind or path in ready inventory')
        if 'preparation_manifest' not in by_kind:
            raise PreparationError('PAIR_INCOMPLETE', 'Preparation manifest reference is required')
        manifest = json.loads(checked_bytes(by_kind['preparation_manifest'], root))
        if type(manifest) is not dict:
            raise PreparationError('MANIFEST_INVALID', 'Manifest must be a JSON object')
        unsigned = {key: value for key, value in manifest.items() if key != 'self_digest'}
        if (digest(unsigned) != manifest.get('self_digest') or manifest.get('request_digest') != pair.request_digest or
            manifest.get('schema_id') != 'aidd-preparation-v1'):
            raise PreparationError('MANIFEST_INVALID', 'Preparation manifest digest/request/schema mismatch')
        request = _request_from_snapshot(manifest['request'])
        if request.case_id != pair.case_id or request.job_id != pair.job_id or request.request_digest != pair.request_digest:
            raise PreparationError('PAIR_IDENTITY', 'Ready pair identity differs from its request')
        raw_kind = 'ligand_source_sdf' if request.ligand is not None else 'ligand_source_smiles'
        forbidden_kind = 'ligand_source_smiles' if request.ligand is not None else 'ligand_source_sdf'
        filenames = {'receptor_pdbqt': 'receptor.pdbqt', 'ligand_pdbqt': 'ligand.pdbqt',
                     'ligand_authoritative': 'ligand_authoritative.sdf', 'atom_mapping': 'atom_mapping.json',
                     'preparation_manifest': 'preparation_manifest.json', 'receptor_source_pdb': 'receptor_source.pdb',
                     raw_kind: 'ligand_source.sdf' if request.ligand is not None else 'ligand_source.smiles'}
        if request.receptor_plan is not None:
            filenames.update(receptor_derived_pdb='receptor_derived.pdb',receptor_repair_report='receptor_repair_report.json')
            if request.receptor_plan.get('schema_id')=='aidd-receptor-model-plan-v2':
                filenames.update(receptor_model_candidate='receptor_model_candidate.pdb',
                    receptor_model_worker='receptor_model_worker.json',receptor_model_stdout='receptor_model_stdout.bin',
                    receptor_model_stderr='receptor_model_stderr.bin',receptor_model_qc='receptor_model_qc.json')
        if request.original_complex is not None:
            filenames['original_complex_pdb'] = 'complex_original.pdb'
            if request.connectivity_selection is None:
                filenames['receptor_projection_map'] = 'receptor_projection_map.json'
            elif 'receptor_projection_map' in by_kind or 'receptor_projection' in manifest:
                raise PreparationError('CONNECTIVITY_SOURCE', 'Disulfide selection does not authorize a scoring projection.')
        elif {'original_complex_pdb', 'receptor_projection_map'} & by_kind.keys() or 'receptor_projection' in manifest:
            raise PreparationError('PROJECTION_SOURCE', 'Projection artifacts require an explicitly bound request')
        if not set(filenames).issubset(by_kind) or forbidden_kind in by_kind:
            raise PreparationError('PAIR_INCOMPLETE', 'Required source copies/output artifacts are missing or conflicting')
        for ref in pair.artifacts:
            if Path(ref.relative_path).parent.as_posix() != request.output_dir:
                raise PreparationError('PAIR_OUTPUT_DIR', 'Every artifact must belong to request.output_dir')
            if ref.kind in filenames and ref.relative_path != request.output_dir + '/' + filenames[ref.kind]:
                raise PreparationError('PAIR_OUTPUT_DIR', 'Required artifact kind/filename does not match the producer contract')
        outputs = manifest['outputs']
        if type(outputs) is not list:
            raise PreparationError('PAIR_INCOMPLETE', 'Manifest outputs must be an inventory array')
        inventory = tuple(ArtifactRef.from_dict(a) for a in outputs)
        if (len({a.kind for a in inventory}) != len(inventory) or
            len({a.relative_path for a in inventory}) != len(inventory)):
            raise PreparationError('PAIR_INCOMPLETE', 'Duplicate manifest output kind/path')
        expected = {a.relative_path: a.to_dict() for a in pair.artifacts if a.kind != 'preparation_manifest'}
        if expected != {a.relative_path: a.to_dict() for a in inventory}:
            raise PreparationError('PAIR_INCOMPLETE', 'Ready artifacts differ from manifest output inventory')
        # Cache exactly the verified bytes for the following cross-checks/accessor.
        data = {kind: checked_bytes(ref, root) for kind, ref in by_kind.items()}
        if json.loads(data['preparation_manifest']) != manifest:
            raise PreparationError('ARTIFACT_CHANGED', 'Manifest changed during checked access')
        sources = _source_agreement(request, data['receptor_source_pdb'], data[raw_kind])
        if manifest.get('source_digests') != sources:
            raise PreparationError('PAIR_SOURCE_MISMATCH', 'Manifest source_digests differ from raw/request/state bytes')
        treatment = _receptor_inputs(request, data['receptor_source_pdb'], data.get('original_complex_pdb'))
        if manifest.get('connectivity_selection') != treatment.connectivity_selection:
            raise PreparationError('CONNECTIVITY_SOURCE', 'Original-complex connectivity receipt differs from replay.')
        retained_record = _diagnose_retained_sources(request, data['receptor_source_pdb'], data[raw_kind], treatment)
        if 'ligand_ring_conformation' in manifest:
            from .rings import check_retained_ring_metadata
            # Optional on historical manifests. A claimed policy must match
            # both checked raw source and retained authoritative coordinates.
            for payload, intent in ((data[raw_kind], request.source_intent),
                                    (data['ligand_authoritative'], 'sdf_3d_trusted')):
                ring_record = inspect_ligand(payload, intent)
                check_retained_ring_metadata(manifest['ligand_ring_conformation'], ring_record, intent)
        if 'stereochemistry' in manifest:
            # Optional on historical records; when claimed, annotation method,
            # provenance shape and declaration interpretation must agree.
            metadata=manifest['stereochemistry']
            if (type(metadata) is not dict or set(metadata)!={'source','authoritative','declaration_method','comparison'} or
                metadata['declaration_method']!=request.ligand_state.get('stereo_method','rdkit_legacy_cip_v1') or
                metadata['comparison']!='ordered heavy identity/bonds and canonical structural stereo; not cross-algorithm R/S strings'):
                raise PreparationError('PAIR_STEREO_METADATA','New stereo metadata contradicts the retained declaration')
            for item in (metadata['source'],metadata['authoritative']):
                if (type(item) is not dict or set(item)!={'method','algorithm','rdkit_version','max_recursive_iterations','scope'} or
                    item['method']!='rdkit_accurate_cip_v1' or item['algorithm']!='rdkit.Chem.rdCIPLabeler.AssignCIPLabels' or
                    type(item['max_recursive_iterations']) is not int or item['max_recursive_iterations']!=100000 or
                    type(item['rdkit_version']) is not str or not item['rdkit_version'].strip() or
                    item['scope']!='labels recomputed on a copy; not experimental absolute-configuration authentication'):
                    raise PreparationError('PAIR_STEREO_METADATA','Unsupported or incomplete accurate-CIP annotation metadata')
            if metadata['source']!=metadata['authoritative']:
                raise PreparationError('PAIR_STEREO_METADATA','Source/authoritative annotation algorithm versions disagree')
        policy = _policy_payload(request)
        if manifest.get('policy_digest') != digest(policy):
            raise PreparationError('MANIFEST_INVALID', 'Policy digest differs from the request/state snapshot')
        if manifest.get('mapping') != 'atom_mapping.json' or manifest.get('stages') != {'ligand': 'completed', 'receptor': 'completed'}:
            raise PreparationError('MANIFEST_INVALID', 'Mapping/stage declarations are inconsistent')
        if request.receptor_plan is not None:
            try:
                require_execute_authorized(AuthorizationPolicy.from_dict(manifest.get('authorization')))
            except (ValueError, TypeError, ExecutionNotAuthorizedError) as exc:
                raise PreparationError('PAIR_REPAIR_INVALID','Repair manifest lacks canonical execution authorization') from exc
            report=json.loads(data['receptor_repair_report'])
            if (type(report.get('tool_settings')) is not dict or
                manifest.get('adapters',{}).get('receptor_repair')!=report['tool_settings']):
                raise PreparationError('PAIR_REPAIR_INVALID','Manifest and repair execution metadata disagree')
            record,expected_report=validate_repair(treatment.data,data['receptor_derived_pdb'],request.receptor_plan,
                                             tool_settings=report.get('tool_settings'))
            if report!=expected_report or manifest.get('receptor_treatment')!=report['disposition']:
                raise PreparationError('PAIR_REPAIR_INVALID','Derived structure, state and repair report disagree')
            if request.receptor_plan.get('schema_id')=='aidd-receptor-model-plan-v2':
                from .model_worker import checked_model_artifacts
                checked_model_artifacts(report,data)
        else:
            record=retained_record
        checked_map,_=receptor_mapping(record,data['receptor_pdbqt'].decode('utf-8'),record.templates)
        graph = check_disulfide_evidence(record, data['receptor_pdbqt'].decode('utf-8'), data.get(NATIVE_ARTIFACT),
                                         manifest.get('adapters', {}).get('receptor', {}).get('disulfides'))
        if graph != manifest.get('receptor_disulfides'):
            raise PreparationError('RECEPTOR_DISULFIDE_EVIDENCE', 'Manifest disulfide receipt differs from native readback.')
        if manifest.get('unobserved_model')!=_unobserved_evidence(request,record,checked_map):
            raise PreparationError('PAIR_UNOBSERVED_MODEL','Retained profile/occupancy/model geometry/mapping uncertainty metadata changed')
        _check_adapter_unobserved(record,checked_map,manifest.get('adapters',{}).get('receptor',{}))
        if treatment.projection:
            checked_projection = projection_report(treatment.projection, data['receptor_source_pdb'],
                data['receptor_derived_pdb'], data['receptor_pdbqt'].decode('utf-8'), report, manifest['adapters']['receptor'])
            if (json.loads(data['receptor_projection_map']) != checked_projection or
                manifest.get('receptor_projection') != _projection_summary(checked_projection, by_kind['receptor_projection_map'].sha256)):
                raise PreparationError('PROJECTION_MAP_CHANGED', 'Retained projection map differs from source-based readback')
        if request.site_intent is not None:
            expected_frame = _site_frame(treatment, request, record, data['receptor_pdbqt'].decode('utf-8'), checked_map)
            if (manifest.get('site_preparation')!=treatment.decisions or manifest.get('site_frame')!=expected_frame):
                raise PreparationError('SITE_PREPARATION_CHANGED','Site decisions/frame report disagree with original source and output')
        retained_map=json.loads(data['atom_mapping'])
        if retained_map.get('receptor_heavy_atoms')!=checked_map:
            raise PreparationError('PAIR_REPAIR_INVALID' if request.receptor_plan is not None else 'PAIR_MAP_INVALID',
                                   'Coordinate-bound receptor mapping disagrees with retained atom map')
        swaps=receptor_name_swaps(checked_map)
        if (retained_map.get('equivalent_name_swaps',[])!=swaps or
            manifest.get('equivalent_name_swaps',[])!=swaps or
            manifest.get('adapters',{}).get('receptor',{}).get('equivalent_name_swaps',[])!=swaps):
            raise PreparationError('PAIR_MAP_INVALID','Equivalent-name swap records disagree with checked correspondence')
        if site_handoff is not None:
            companion=read_checked_site_handoff(pair,root,site_handoff,expected_job=expected_job)
            # Keep the original digest-checked payload intact inside a distinct view.
            view={'schema_id':'aidd-preparation-site-view-v1',
                  'preparation_manifest':manifest,'site_handoff':companion}
            return dict(view,self_digest=digest(view))
        if expected_job is not None:
            raise PreparationError('SITE_HANDOFF_INVALID','expected_job requires a site_handoff',stage='site')
        return manifest
    except PreparationError:
        raise
    except (ValueError, TypeError, KeyError, AttributeError) as exc:
        raise PreparationError('MANIFEST_INVALID', f'Malformed preparation inventory/manifest: {exc}') from exc


def validate_ready_pair(pair, root):
    read_checked_manifest(pair, root)
    return True


def bind_site_handoff(pair, root, site, job, *, reference=None):
    """Attach a companion without modifying any completed preparation artifact."""
    from .site import check_site, SiteBackendJob
    from aidd_docking.backends.vina import require_vina_grid_box
    try:
        require_vina_grid_box(site.size)
    except ValueError as exc:
        raise PreparationError('SITE_GRID_UNALIGNED', str(exc), stage='site') from exc
    manifest=read_checked_manifest(pair,root)
    _check_fixed_site(manifest,pair,root,site)
    refs={a.kind:a for a in pair.artifacts}
    receptor=refs['receptor_pdbqt']
    if site.reference_coordinates:
        if reference is None:
            reference=next((a for a in pair.artifacts if a.sha256==site.reference_sha256 and
                            a.kind in ('ligand_source_sdf','ligand_authoritative')),None)
        if not isinstance(reference,ArtifactRef):
            raise PreparationError('SITE_REFERENCE_REQUIRED','Supply a checked reference ArtifactRef or use a retained ligand source')
        reference_data=checked_bytes(reference,root)
    else:
        if reference is not None:
            raise PreparationError('SITE_INVALID','Reference artifact supplied for a site without reference geometry')
        reference_data=None
    checks=check_site(site,receptor_data=checked_bytes(receptor,root),reference_data=reference_data)
    handoff_request={key:getattr(job,key) for key in ('output_dir','seed','seed_source','seed_policy')}
    payload={'schema_id':'aidd-preparation-site-handoff-v2','case_id':pair.case_id,'job_id':pair.job_id,
             'request_digest':pair.request_digest,'preparation_manifest':refs['preparation_manifest'].to_dict(),
             'receptor':receptor.to_dict(),'reference':reference.to_dict() if reference is not None else None,
             'site':site.to_dict(),'checks':checks,'handoff_request':handoff_request,'backend_job':job.to_dict()}
    payload['self_digest']=digest(payload)
    read_checked_site_handoff(pair,root,payload,expected_job=job)
    return SiteBackendJob(**job.to_dict(),_site_record_json=json.dumps(payload,sort_keys=True))


def _site_handoff_expected_job(pair, refs, site, handoff_request):
    """Reconstruct the producer's entire wire from pair/site/request and defaults.

    The request declares user choices; it is not an independently trusted intent.
    Tuning is not a request option in ReadyPair.backend_job and stays at defaults.
    """
    from aidd_docking.backends.contracts import BackendJob
    if type(handoff_request) is not dict or set(handoff_request)!={'output_dir','seed','seed_source','seed_policy'}:
        raise ValueError('Unexpected site handoff request fields')
    center=tuple(str(v) for v in site.center); size=tuple(str(v) for v in site.size)
    return BackendJob(job_id=pair.job_id,receptor_pdbqt=refs['receptor_pdbqt'].relative_path,
                      ligand_pdbqt=refs['ligand_pdbqt'].relative_path,
                      center_x=center[0],center_y=center[1],center_z=center[2],
                      box_x=size[0],box_y=size[1],box_z=size[2],**handoff_request)


def _check_fixed_site(manifest,pair,root,site):
    intent=manifest['request'].get('site_intent')
    if intent is not None:
        from .pocket import bind_fixed_site
        refs={a.kind:a for a in pair.artifacts}
        expected=bind_fixed_site(checked_bytes(refs['receptor_source_pdb'],root),intent,refs['receptor_pdbqt'].sha256)
        if site.to_dict()!=expected.to_dict():
            raise PreparationError('SITE_INTENT_CHANGED','Prepared handoff must preserve the original source-selected box/frame/reference')


def read_checked_site_handoff(pair, root, payload, *, expected_job=None):
    """Check retained bytes, geometry and complete declared job consistency.

    A self digest is not authentication. To compare with original intent, supply
    an expected_job retained independently of this mutable companion.
    """
    from .site import SiteDefinition, check_site
    from aidd_docking.backends.contracts import BackendJob
    from aidd_docking.backends.vina import resolve_seed
    manifest=read_checked_manifest(pair,root)
    try:
        if type(payload) is dict and payload.get('schema_id')=='aidd-preparation-site-handoff-v1':
            raise ValueError('v1 lacks a declared handoff request; regenerate v2 from the original job request')
        fields={'schema_id','case_id','job_id','request_digest','preparation_manifest',
                'receptor','reference','site','checks','handoff_request','backend_job','self_digest'}
        if type(payload) is not dict or set(payload)!=fields:
            raise ValueError('Unexpected site handoff fields')
        unsigned={k:v for k,v in payload.items() if k!='self_digest'}
        if digest(unsigned)!=payload['self_digest'] or payload['schema_id']!='aidd-preparation-site-handoff-v2':
            raise ValueError('Site handoff digest/schema mismatch')
        refs={a.kind:a for a in pair.artifacts}
        if (payload['case_id']!=pair.case_id or payload['job_id']!=pair.job_id or
            payload['request_digest']!=pair.request_digest or
            payload['preparation_manifest']!=refs['preparation_manifest'].to_dict() or
            payload['receptor']!=refs['receptor_pdbqt'].to_dict()):
            raise ValueError('Site handoff belongs to a different prepared pair')
        site=SiteDefinition.from_dict(payload['site'])
        _check_fixed_site(manifest,pair,root,site)
        reference=ArtifactRef.from_dict(payload['reference']) if payload['reference'] is not None else None
        if bool(site.reference_coordinates)!=(reference is not None):
            raise ValueError('Site/reference artifact presence differs')
        checks=check_site(site,receptor_data=checked_bytes(refs['receptor_pdbqt'],root),
                          reference_data=checked_bytes(reference,root) if reference is not None else None)
        if digest(checks)!=digest(payload['checks']):
            raise ValueError('Retained site checks disagree with geometry')
        job=BackendJob.from_dict(payload['backend_job'])
        reconstructed=_site_handoff_expected_job(pair,refs,site,payload['handoff_request'])
        if digest(job.to_dict())!=digest(reconstructed.to_dict()):
            raise ValueError('Complete BackendJob wire differs from pair/site/declared request/producer defaults')
        prep_dir=str(Path(refs['receptor_pdbqt'].relative_path).parent)
        if job.output_dir==prep_dir or job.output_dir.startswith(prep_dir+'/') or prep_dir.startswith(job.output_dir+'/'):
            raise ValueError('Backend output aliases immutable preparation')
        _,source=resolve_seed(job)
        if source!=job.seed_source:
            raise ValueError('Backend seed source differs')
        if expected_job is not None:
            if not isinstance(expected_job,BackendJob):
                raise ValueError('expected_job must be an independently retained BackendJob')
            trusted=BackendJob.from_dict(expected_job.to_dict())
            if digest(job.to_dict())!=digest(trusted.to_dict()):
                raise ValueError('BackendJob differs from the trusted expected_job')
        return json_value(payload)
    except PreparationError:
        raise
    except (ValueError,TypeError,KeyError,AttributeError) as exc:
        raise PreparationError('SITE_HANDOFF_INVALID',str(exc),stage='site') from exc


def read_checked_diagnostics(result, root):
    """Check diagnostic bytes, request identifiers and result field agreement.

    Expected source digests do not establish retained raw-copy integrity. Early
    attempted failures may retain identifiers only; no original paths are read.
    """
    records = []
    try:
        if not isinstance(result, PreparationResult):
            raise PreparationError('DIAGNOSTIC_INVALID', 'Use a preparation result')
        for ref in result.diagnostics:
            if (not isinstance(ref, ArtifactRef) or not result.attempt_dir or
                Path(ref.relative_path).parent.as_posix() != result.attempt_dir):
                raise PreparationError('DIAGNOSTIC_INVALID', 'Failure record must belong to its isolated attempt')
            record = json.loads(checked_bytes(ref, root))
            if type(record) is not dict:
                raise PreparationError('DIAGNOSTIC_INVALID', 'Failure record must be an object')
            request = _request_from_snapshot(record['request'])
            failure_binding = list(zip(result.failure_stages, [f.to_dict() for f in result.failures]))
            if (record.get('schema_id') != 'aidd-preparation-failure-v1' or
                record.get('request_digest') != result.request_digest or request.request_digest != result.request_digest or
                record.get('status') != result.status or len(result.failure_stages) != len(result.failures) or
                (record.get('stage'), record.get('failure')) not in failure_binding or
                record.get('ligand_status') != result.ligand_status or
                record.get('receptor_status') != result.receptor_status or
                record.get('source_digests') != _expected_source_identifiers(request)):
                raise PreparationError('DIAGNOSTIC_INVALID', 'Failure source/status/stage fields disagree with request/result')
            records.append(record)
        return tuple(records)
    except PreparationError as exc:
        if exc.code in ('ARTIFACT_CHANGED', 'ARTIFACT_MISSING', 'PATH_SYMLINK', 'PATH_ESCAPE', 'DIAGNOSTIC_INVALID'):
            raise
        raise PreparationError('DIAGNOSTIC_INVALID', f'Invalid failure request/record: {exc}') from exc
    except (ValueError, TypeError, KeyError, AttributeError) as exc:
        raise PreparationError('DIAGNOSTIC_INVALID', f'Malformed failure diagnostic: {exc}') from exc


def prepare(request, *, root, authorization=None, adapters: PreparationAdapters | None = None):
    """Explicit execution only. No default real adapters; mocks are caller-injected."""
    inspection=inspect_preparation(request,root=root)
    if inspection.status=='blocked':
        return PreparationResult(inspection.request_digest,'blocked',failures=inspection.failures,
                                 failure_stages=tuple('inspection' for _ in inspection.failures))
    stage='authorization'; attempt=None; receptor_status=ligand_status='not_attempted'
    original_digest=inspection.request_digest
    request_snapshot=request.to_dict()
    adapter_records={}
    source_digests=_expected_source_identifiers(request)
    try:
        require_execute_authorized(authorization)
        if not isinstance(adapters,PreparationAdapters) or any(not callable(getattr(a,'prepare',None)) for a in (adapters.ligand,adapters.ligand_pdbqt,adapters.receptor)):
            raise PreparationError('ADAPTER_REQUIRED','Explicit ligand/RDKit and ligand/receptor Meeko adapters are required')
        if request.request_digest != original_digest:
            raise PreparationError('REQUEST_CHANGED', 'Request changed after inspection')
        stage='transaction'
        destination=safe_path(root,request.output_dir)
        destination.parent.mkdir(parents=True,exist_ok=True)
        safe_path(root,request.output_dir)
        attempt=Path(tempfile.mkdtemp(prefix=f'.{destination.name}.attempt-',dir=destination.parent))
        attempt_relative=attempt.relative_to(Path(root).absolute()).as_posix()
        receptor_raw=checked_bytes(request.receptor,root)
        original = checked_bytes(request.original_complex, root) if request.original_complex else None
        treatment = _receptor_inputs(request, receptor_raw, original)
        if original is not None:
            _write_new(attempt/'complex_original.pdb', original)
        ligand_raw=checked_bytes(request.ligand,root) if request.ligand else request.smiles.encode()
        source_digests={'receptor':sha256_bytes(receptor_raw),'ligand':sha256_bytes(ligand_raw)}
        _write_new(attempt/'receptor_source.pdb', receptor_raw)
        raw_name='ligand_source.sdf' if request.ligand else 'ligand_source.smiles'
        _write_new(attempt/raw_name, ligand_raw)
        receptor_record=inspection.receptor_record
        receptor_input=attempt/'receptor_source.pdb'
        repair_report=None
        if request.receptor_plan is not None:
            stage='receptor_repair';receptor_status='failed'
            repair_options={}
            if request.receptor_plan.get('schema_id')=='aidd-receptor-model-plan-v2':
                repair_options['work_dir']=attempt
            derived,receptor_record,repair_report=execute_repair(treatment.data,request.receptor_plan,
                authorization=authorization,adapter=adapters.receptor_repair,**repair_options)
            adapter_records['receptor_repair']=json_value(repair_report['tool_settings'])
            _write_new(attempt/'receptor_derived.pdb',derived)
            _write_json(attempt/'receptor_repair_report.json',repair_report)
            receptor_input=attempt/'receptor_derived.pdb'
            receptor_status='not_attempted'
        stage='ligand'; ligand_status='failed'
        sdf, ligand_prov=adapters.ligand.prepare(inspection.ligand_record,route=inspection.ligand_route,
                                                policy=request.generation,authorization=authorization)
        adapter_records['ligand']=json_value(ligand_prov)
        if not isinstance(sdf,bytes) or not sdf:
            raise PreparationError('SDF_EMPTY','Ligand adapter returned no authoritative SDF',blocked=False)
        authoritative=inspect_ligand(sdf,'sdf_3d_trusted')
        compare_identity(inspection.ligand_record,authoritative)
        if authoritative.implicit_h:
            raise PreparationError('SDF_HYDROGENS','Authoritative SDF must retain all explicit hydrogens',blocked=False)
        sdf_error=0.0
        if inspection.ligand_route=='preserve':
            sdf_error=coordinate_error(inspection.ligand_record,authoritative)
            if sdf_error>0.000100001:
                raise PreparationError('LIGAND_COORDINATES_CHANGED','Serialized SDF heavy positions changed beyond precision',blocked=False)
        _write_new(attempt/'ligand_authoritative.sdf', sdf)
        pdbqt, meeko_prov=adapters.ligand_pdbqt.prepare(authoritative,authorization=authorization)
        adapter_records['ligand_pdbqt']=json_value(meeko_prov)
        indices,merged,ligand_error=ligand_mapping(authoritative,pdbqt)
        _write_new(attempt/'ligand.pdbqt', pdbqt.encode('utf-8'))
        ligand_status='completed'
        stage='receptor'; receptor_status='failed'
        receptor_text,effective,receptor_prov=adapters.receptor.prepare(receptor_input,receptor_record,
                                                                     work_dir=attempt,authorization=authorization)
        adapter_records['receptor']=json_value(receptor_prov)
        if effective != treatment.state['templates']:
            raise PreparationError('RECEPTOR_TEMPLATE_CHANGED', 'Effective templates differ from the digest-bound declaration', blocked=False)
        receptor_map,receptor_error=receptor_mapping(receptor_record,receptor_text,effective)
        _check_adapter_unobserved(receptor_record,receptor_map,adapter_records['receptor'])
        unobserved=_unobserved_evidence(request,receptor_record,receptor_map)
        site_frame=None
        if request.site_intent is not None:
            site_frame = _site_frame(treatment, request, receptor_record, receptor_text, receptor_map)
        swaps=receptor_name_swaps(receptor_map)
        if swaps:
            if adapter_records['receptor'].get('equivalent_name_swaps',swaps)!=swaps:
                raise PreparationError('RECEPTOR_MAP_INVALID','Adapter swap record contradicts coordinate correspondence',blocked=False)
            adapter_records['receptor']['equivalent_name_swaps']=swaps
        _write_new(attempt/'receptor.pdbqt', receptor_text.encode('utf-8'))
        graph_path = attempt/'native_receptor.json'
        graph = check_disulfide_evidence(receptor_record, receptor_text,
            graph_path.read_bytes() if receptor_record.disulfides and graph_path.is_file() and not graph_path.is_symlink() else None,
            adapter_records['receptor'].get('disulfides'))
        receptor_status='completed'
        stage='postcheck'
        # Independent re-reads detect adapter changes, not just the returned values.
        for ref in (request.receptor, request.ligand, request.original_complex):
            if ref is not None:
                checked_bytes(ref,root)
        if original is not None and (attempt/'complex_original.pdb').read_bytes() != original:
            raise PreparationError('TRANSACTION_CHANGED', 'Original complex copy changed during preparation', blocked=False)
        if (request.request_digest!=original_digest or (attempt/'receptor_source.pdb').read_bytes()!=receptor_raw
            or (attempt/raw_name).read_bytes()!=ligand_raw or (attempt/'ligand_authoritative.sdf').read_bytes()!=sdf
            or (attempt/'ligand.pdbqt').read_text()!=pdbqt or (attempt/'receptor.pdbqt').read_text()!=receptor_text):
            raise PreparationError('TRANSACTION_CHANGED','Request/source/intermediate artifact changed during preparation',blocked=False)
        heavy_map=[{'original_index':i,'authoritative_index':j,'pdbqt_serial':indices[j], 'element':authoritative.elements[j]}
                   for i,j in zip(inspection.ligand_record.heavy_indices,authoritative.heavy_indices)]
        mapping={'schema_id':'aidd-preparation-atom-map-v1','sdf_index_base':0,'pdbqt_serial_base':1,
                 'ligand_heavy_atoms':heavy_map,'ligand_hydrogens':[
                    {'authoritative_index':i,'pdbqt_serial':indices.get(i),'representation':'merged_nonpolar_h' if i in merged else 'retained'}
                    for i,e in enumerate(authoritative.elements) if e=='H'], 'receptor_heavy_atoms':receptor_map}
        if swaps:
            mapping['equivalent_name_swaps']=swaps
        _write_json(attempt/'atom_mapping.json',mapping)
        if json.loads((attempt/'atom_mapping.json').read_text()) != mapping:
            raise PreparationError('MAPPING_CHANGED','Serialized atom mapping differs from checked mapping',blocked=False)
        names={'ligand_authoritative.sdf':'ligand_authoritative','ligand.pdbqt':'ligand_pdbqt','receptor.pdbqt':'receptor_pdbqt',
               'atom_mapping.json':'atom_mapping'}
        projection_summary = None
        if treatment.connectivity_selection is not None:
            names['complex_original.pdb'] = 'original_complex_pdb'
        if repair_report is not None:
            # Revalidate after other adapters have run: no intermediate mutation.
            checked_derived = (attempt/'receptor_derived.pdb').read_bytes()
            checked_record,checked_report=validate_repair(treatment.data,checked_derived,request.receptor_plan,
                                                        tool_settings=repair_report['tool_settings'])
            if checked_report!=repair_report or json.loads((attempt/'receptor_repair_report.json').read_bytes())!=repair_report:
                raise PreparationError('REPAIR_CHANGED','Repair artifacts changed during preparation',blocked=False)
            names.update({'receptor_derived.pdb':'receptor_derived_pdb','receptor_repair_report.json':'receptor_repair_report'})
            if treatment.projection:
                report = projection_report(treatment.projection, receptor_raw, checked_derived, receptor_text,
                                           checked_report, adapter_records['receptor'])
                projection_path = attempt/'receptor_projection_map.json'
                _write_json(projection_path, report)
                projection_summary = _projection_summary(report, sha256_bytes(projection_path.read_bytes()))
                names.update({'complex_original.pdb': 'original_complex_pdb',
                              'receptor_projection_map.json': 'receptor_projection_map'})
            if request.receptor_plan.get('schema_id')=='aidd-receptor-model-plan-v2':
                names.update({'receptor_model_candidate.pdb':'receptor_model_candidate',
                    'receptor_model_worker.json':'receptor_model_worker','receptor_model_stdout.bin':'receptor_model_stdout',
                    'receptor_model_stderr.bin':'receptor_model_stderr','receptor_model_qc.json':'receptor_model_qc'})
        artifacts=[]
        for path in sorted(attempt.iterdir()):
            if path.is_symlink() or not path.is_file():
                raise PreparationError('ATTEMPT_INVALID','Unexpected symlink/non-file in owned attempt',blocked=False)
            artifacts.append(file_ref(path,request.output_dir+'/'+path.name,kind=names.get(path.name)))
        versions={}
        for package in ('aidd-docking','rdkit','meeko'):
            try:
                versions[package]=importlib.metadata.version(package)
            except importlib.metadata.PackageNotFoundError:
                versions[package]='not_installed'
        manifest={'schema_id':'aidd-preparation-v1','request':request.to_dict(),'request_digest':original_digest,
                  'policy_digest':digest(_policy_payload(request)),
                  'source_digests':{'receptor':sha256_bytes(receptor_raw),'ligand':sha256_bytes(ligand_raw)},
                  'authorization':authorization.to_dict(),'versions':versions,'adapters':adapter_records,
                  'outputs':[a.to_dict() for a in artifacts], 'mapping':'atom_mapping.json',
                  'coordinate_checks':{'sdf_heavy_max_axis_error':sdf_error if inspection.ligand_route=='preserve' else None,
                                       'ligand_pdbqt_max_axis_error':ligand_error,'receptor_pdbqt_max_axis_error':receptor_error},
                  'stages':{'ligand':'completed','receptor':'completed'},'warnings':['Real adapters and chemical backend correctness require separate acceptance.']}
        source_annotation=inspection.ligand_record.stereo_method
        authoritative_annotation=authoritative.stereo_method
        ring_metadata = getattr(inspection.ligand_record, 'ring_conformation', None)
        if ring_metadata is not None:
            from .rings import check_ring_metadata
            check_ring_metadata(ring_metadata, getattr(authoritative, 'ring_conformation', None))
            manifest['ligand_ring_conformation'] = ring_metadata
            manifest['warnings'].append('Rigid backend: fixed input ring conformations; no ring-pucker sampling.')
        if source_annotation or authoritative_annotation:
            if not source_annotation or not authoritative_annotation:
                raise PreparationError('PAIR_STEREO_METADATA','Source/authoritative annotation evidence is incomplete',blocked=False)
            manifest['stereochemistry']={'source':source_annotation,'authoritative':authoritative_annotation,
                'declaration_method':request.ligand_state.get('stereo_method','rdkit_legacy_cip_v1'),
                'comparison':'ordered heavy identity/bonds and canonical structural stereo; not cross-algorithm R/S strings'}
        else:
            # Explicitly injected chemistry records may have no toolkit evidence.
            # Do not fabricate accurate-CIP/version claims or import chemistry here.
            manifest['warnings'].append('CIP annotation metadata not supplied by the chemistry boundary; not_assessed.')
        if unobserved is not None:
            manifest['unobserved_model']=unobserved
            manifest['warnings']+=unobserved['warnings']
        if swaps:
            manifest['equivalent_name_swaps']=swaps
        if request.site_intent is not None:
            manifest['site_preparation']=treatment.decisions
            manifest['site_frame']=site_frame
        if repair_report is not None:
            manifest['receptor_treatment']=repair_report['disposition']
            manifest['warnings']+=['Reviewed receptor issues/terminal treatment retained in receptor_repair_report.json.']
            manifest['warnings']+=repair_report.get('warnings',[]) if request.receptor_plan.get('schema_id')=='aidd-receptor-model-plan-v2' else []
        if treatment.connectivity_selection is not None:
            manifest['connectivity_selection'] = treatment.connectivity_selection
        if graph is not None:
            manifest['receptor_disulfides'] = graph
            manifest['warnings'].append(graph['note'])
        if projection_summary is not None:
            manifest['receptor_projection'] = projection_summary
            manifest['warnings'].append(projection_summary['note'])
        manifest['self_digest']=digest(manifest)
        _write_json(attempt/'preparation_manifest.json',manifest)
        if json.loads((attempt/'preparation_manifest.json').read_text()) != manifest:
            raise PreparationError('MANIFEST_CHANGED', 'Serialized manifest differs from the checked payload', blocked=False)
        artifacts.append(file_ref(attempt/'preparation_manifest.json',request.output_dir+'/preparation_manifest.json',kind='preparation_manifest'))
        # Check exact bytes again immediately before publication, including the map/manifest.
        for ref in artifacts:
            local=attempt/Path(ref.relative_path).name
            if local.is_symlink() or sha256_bytes(local.read_bytes())!=ref.sha256 or local.stat().st_size!=ref.size_bytes:
                raise PreparationError('ARTIFACT_CHANGED','Output changed before publication',blocked=False)
        safe_path(root,request.output_dir)
        stage='publication'
        publish_no_replace(attempt,destination)
        pair=ReadyPair(request.case_id,request.job_id,original_digest,tuple(artifacts))
        validate_ready_pair(pair,root)
        return PreparationResult(original_digest,'completed',receptor_status,ligand_status,warnings=tuple(manifest['warnings']),
                                 ready_pair=pair,artifacts=pair.artifacts)
    except Exception as exc:
        blocked = stage == 'authorization' or (isinstance(exc,PreparationError) and exc.blocked and
                    (stage == 'transaction' or exc.code in ('DEPENDENCY_MISSING','DEPENDENCY_VERSION','PUBLICATION_UNSUPPORTED','REPAIR_ADAPTER_REQUIRED')))
        code=exc.code if isinstance(exc,PreparationError) else 'EXECUTION_NOT_AUTHORIZED' if stage=='authorization' else 'ADAPTER_ERROR'
        if attempt is not None and (not attempt.is_dir() or attempt.is_symlink()):
            # A publication-time failure must still retain an isolated diagnostic.
            attempt=Path(tempfile.mkdtemp(prefix=f'.{destination.name}.failure-',dir=destination.parent))
            attempt_relative=attempt.relative_to(Path(root).absolute()).as_posix()
        result=PreparationResult(original_digest,'blocked' if blocked else 'failed',receptor_status,ligand_status,
                                 failures=(FailureRecord(code=code,message=str(exc) or type(exc).__name__),),failure_stages=(stage,),
                                 attempt_dir=attempt_relative if attempt is not None else None)
        if attempt is not None and attempt.is_dir() and not attempt.is_symlink():
            diagnostic=attempt/'failure.json'
            if diagnostic.exists() or diagnostic.is_symlink():
                diagnostic=attempt/'workflow_failure.json'
            failure_payload={'schema_id':'aidd-preparation-failure-v1','request_digest':original_digest,
                                             'request':request_snapshot,'source_digests':source_digests,
                                             'adapters':adapter_records,'status':result.status,
                                             'stage':stage,'failure':result.failures[0].to_dict(),
                                             'ligand_status':ligand_status,'receptor_status':receptor_status}
            if request.receptor_plan is not None and request.receptor_plan.get('schema_id')=='aidd-receptor-model-plan-v2':
                failure_payload['upstream_evidence']=json_value(getattr(exc,'evidence',{}))
            _write_json(diagnostic,failure_payload)
            result=replace(result,diagnostics=(file_ref(diagnostic,attempt_relative+'/'+diagnostic.name,kind='preparation_failure'),))
        return result
