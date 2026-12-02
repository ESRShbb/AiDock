"""Thin public-stage calls and explicit test-only adapters, with actual roots.

No optional scientific/native libraries are imported until a stage is invoked.
Injected adapters are trusted test code, never selected by user configuration.
"""
from __future__ import annotations

from dataclasses import dataclass
from functools import partial
from pathlib import Path
from typing import Any, Callable

from ._io import EntryError, binding, evidence_snapshot, loads, read_file, sha


@dataclass(frozen=True)
class Prepared:
    pair: Any
    root: Path


@dataclass(frozen=True)
class Bound:
    prepared: Prepared
    job: Any
    expected_job: Any
    reference: Any = None
    reference_root: Path | None = None


@dataclass(frozen=True)
class Executed:
    directory: Path
    execution: Any
    execution_record: dict


@dataclass(frozen=True)
class EntryAdapters:
    """Explicit private run(_adapters=...) seam; all four callbacks required.

    kind is synthetic or retained_replay for callers. Retained roots/job/records
    must remain original. anchors are independently supplied file bindings, not
    a self-authenticating signature. No CLI/config adapter import exists.
    """
    prepare: Callable
    bind: Callable
    dock: Callable
    deliver: Callable
    kind: str
    anchors: tuple = ()


def prepare_stage(request, *, root, authorization):
    from aidd_docking.preparation import prepare, PreparationAdapters, PDBFixerAdapter
    from aidd_docking.preparation.ligand import RDKitLigandAdapter
    from aidd_docking.preparation.meeko_adapter import MeekoLigandAdapter, MeekoReceptorAdapter
    adapters = PreparationAdapters(RDKitLigandAdapter(), MeekoLigandAdapter(), MeekoReceptorAdapter(),
                                   PDBFixerAdapter() if request.receptor_plan is not None else None)
    return prepared_result(prepare(request, root=root, authorization=authorization, adapters=adapters), root)


def prepared_result(result, root):
    """Preserve preparation refusal codes/stages/attempt diagnostics verbatim."""
    from aidd_docking.preparation import PreparationResult
    if not isinstance(result, PreparationResult):
        raise EntryError("ENTRY_PREPARATION_INVALID", "Preparation did not return its public result contract", stage="preparation", blocked=False)
    if result.status!="completed":
        failures = [dict(f.to_dict(), stage=s) for f,s in zip(result.failures,result.failure_stages)]
        first = failures[0] if failures else {"code":"ENTRY_PREPARATION_INVALID","stage":"preparation","message":"No completed pair"}
        raise EntryError(first["code"], first["message"], stage=first["stage"], blocked=result.status=="blocked",
                         evidence={"upstream_failures":failures,"attempt_dir":result.attempt_dir,
                                   "diagnostics":[a.to_dict() for a in result.diagnostics],"warnings":list(result.warnings)})
    return Prepared(result.ready_pair, Path(root))


def artifact(path, relative, kind):
    from aidd_docking.core.artifacts import ArtifactRef
    data = binding(path, kind)
    return ArtifactRef(kind, relative, data["sha256"], data["size_bytes"], "application/json" if path.suffix==".json" else "text/plain", "aidd_docking.entry")


def bind_stage(prepared, *, config, run_dir):
    from aidd_docking.backends.contracts import BackendJob
    from aidd_docking.preparation import site_from_explicit, site_from_reference_ligand
    from aidd_docking.preparation.workflow import checked_bytes
    cfg, pair, root = config, prepared.pair, prepared.root
    refs = {a.kind:a for a in pair.artifacts}
    site_cfg = cfg["site"]
    kwargs = dict(receptor_sha256=refs["receptor_pdbqt"].sha256,
                  frame_id=site_cfg["frame_id"], frame_source=site_cfg["frame_source"])
    reference = None
    if "reference" in cfg:
        item = cfg["reference"]
        relative='inputs/reference_normalized.sdf' if 'reference' in cfg.get('input_normalization',{}) else 'inputs/reference.'+item['format']
        reference = artifact(Path(run_dir)/relative, relative, "site_reference")
        kwargs.update(reference_data=checked_bytes(reference,root), reference_format=item["format"],
                      reference_frame_id=item["frame_id"], reference_frame_source=item["frame_source"])
    if 'site_intent' in cfg:
        from aidd_docking.preparation.pocket import bind_fixed_site
        manifest=pair.checked_manifest(root=root)
        if manifest['request'].get('site_intent')!=cfg['site_intent']:
            raise EntryError('ENTRY_SITE_INVALID','Prepared request lost or changed the original site intent',stage='site',blocked=False)
        original=checked_bytes(refs['receptor_source_pdb'],root)
        site=bind_fixed_site(original,cfg['site_intent'],refs['receptor_pdbqt'].sha256)
    elif site_cfg["method"]=="explicit":
        site = site_from_explicit(site_cfg["center"], site_cfg["size"], **kwargs)
    else:
        site = site_from_reference_ligand(padding=site_cfg["padding"], **kwargs)
    # Retain intent independently BEFORE the companion producer runs. The
    # companion's own copy/digest cannot establish caller authentication.
    expected = BackendJob(pair.job_id, refs["receptor_pdbqt"].relative_path, refs["ligand_pdbqt"].relative_path,
        *(str(v) for v in site.center), *(str(v) for v in site.size), output_dir="docking",
        seed=cfg["vina"]["seed"], seed_source=cfg["vina"]["seed_source"], seed_policy=cfg["vina"]["seed_policy"])
    job = pair.backend_job(root=root, site=site, reference=reference, output_dir=expected.output_dir,
                           seed=expected.seed, seed_source=expected.seed_source, seed_policy=expected.seed_policy)
    return Bound(prepared, job, expected, reference, Path(root))


def dock_stage(bound, *, authorization, executable, run_dir, _on_runner_return=None):
    from aidd_docking.backends.vina_native import NativeVinaRunner
    result = NativeVinaRunner().run_job(bound.job, pair=bound.prepared.pair, root=bound.prepared.root,
        expected_job=bound.expected_job, authorization=authorization, executable=executable, output_root=run_dir)
    if _on_runner_return is not None:
        # The existing runner can return normally only after its single probe
        # and docking attempt. Capture this control-flow fact before touching
        # the returned record or building/validating the persisted ArtifactRef.
        _on_runner_return()
    return Executed(result.job_directory, artifact(result.job_directory/"execution.json", "execution.json", "native_execution"),
                    result.execution_record)


def deliver_stage(bound, execution, *, config, authorization, run_dir):
    from aidd_docking.results import CommonFrame, deliver_results
    frame = None
    if bound.reference is not None:
        site = config["site"]; ref = config["reference"]
        receptor = next(a for a in bound.prepared.pair.artifacts if a.kind=="receptor_pdbqt")
        frame = CommonFrame(site["frame_id"], ref["frame_id"], site["frame_source"], ref["frame_source"],
                            receptor.sha256, bound.reference.sha256)
    return deliver_results(bound.prepared.pair, preparation_root=bound.prepared.root,
        run_root=execution.directory, execution=execution.execution, expected_job=bound.expected_job,
        output_root=run_dir, output_dir="results", reference=bound.reference, reference_root=bound.reference_root,
        common_frame=frame, limitations=config["limitations"], authorization=authorization)


def production_adapters(*, _on_runner_return=None):
    return EntryAdapters(prepare_stage, bind_stage, partial(dock_stage, _on_runner_return=_on_runner_return), deliver_stage, "native")


def returned_snapshot(value):
    """Copy only known record fields; rejected returns remain untrusted claims."""
    from aidd_docking.backends.contracts import BackendJob
    from aidd_docking.core.artifacts import ArtifactRef
    from aidd_docking.preparation import ReadyPair, SiteBackendJob
    from aidd_docking.results import ResultBundle
    # Put locator/reference fields before potentially large records/QC. The
    # bounded copy may truncate payloads but should retain how to inspect them.
    if type(value) is Prepared:
        value = {"root":value.root, "pair":value.pair}
    elif type(value) is Bound:
        value = {"preparation_root":value.prepared.root if type(value.prepared) is Prepared else value.prepared,
                 "reference_root":value.reference_root, "reference":value.reference,
                 "expected_job":value.expected_job, "job":value.job, "prepared":value.prepared}
    elif type(value) is Executed:
        value = {"directory":value.directory, "execution":value.execution, "execution_record":value.execution_record}
    elif type(value) is ResultBundle:
        value = {"directory":value.directory, "provenance":value.provenance, "failures":value.failures, "qc":value.qc}
    return evidence_snapshot(value, record_types=(Prepared, Bound, Executed,
        ReadyPair, SiteBackendJob, BackendJob, ArtifactRef, ResultBundle))


def validate_prepared(value, request, config, run_dir, kind):
    from aidd_docking.preparation import ReadyPair
    if not isinstance(value, Prepared) or not isinstance(value.pair, ReadyPair):
        raise EntryError("ENTRY_PREPARATION_INVALID", "Require Prepared with a checked ReadyPair", stage="preparation", blocked=False)
    manifest = value.pair.checked_manifest(root=value.root)
    retained = manifest["request"]
    expected = request.to_dict()
    for field in ("case_id","job_id","ligand_state_id","source_intent","receptor_state","ligand_state","receptor_plan","site_intent","original_complex"):
        if retained.get(field)!=expected.get(field):
            raise EntryError("ENTRY_PREPARATION_INVALID", "Prepared request differs from configured intent: "+field, stage="preparation", blocked=False)
    if kind!="retained_replay" and (Path(value.root)!=run_dir or retained!=expected):
        raise EntryError("ENTRY_PREPARATION_INVALID", "New preparation must use the new request/root unchanged", stage="preparation", blocked=False)
    return manifest


def validate_bound(value, prepared, config, kind):
    from aidd_docking.backends.contracts import BackendJob
    from aidd_docking.preparation import read_checked_site_handoff, SiteBackendJob
    from aidd_docking.preparation.workflow import checked_bytes
    if (not isinstance(value, Bound) or value.prepared!=prepared or type(value.job) is not SiteBackendJob or
        not isinstance(value.expected_job, BackendJob)):
        raise EntryError("ENTRY_SITE_INVALID", "Require the same Prepared, site job and independent expected job", stage="site", blocked=False)
    payload = read_checked_site_handoff(prepared.pair, prepared.root, value.job.site_record, expected_job=value.expected_job)
    if value.job.to_dict()!=value.expected_job.to_dict():
        raise EntryError("ENTRY_SITE_INVALID", "Actual site job differs from caller intent", stage="site", blocked=False)
    if kind != 'retained_replay':
        from aidd_docking.backends.vina import require_vina_grid_box
        try:
            require_vina_grid_box(tuple(float(getattr(value.expected_job,'box_'+a)) for a in 'xyz'))
        except ValueError as exc:
            raise EntryError('ENTRY_SITE_INVALID', str(exc), stage='site', blocked=False) from exc
    for key in ("seed","seed_source","seed_policy","exhaustiveness","num_modes","cpu"):
        if getattr(value.expected_job,key)!=config["vina"][key]:
            raise EntryError("ENTRY_SITE_INVALID", "Recorded job differs from configured Vina intent: "+key, stage="site", blocked=False)
    if kind!="retained_replay" and value.expected_job.output_dir!="docking":
        raise EntryError("ENTRY_SITE_INVALID", "New execution output must be docking", stage="site", blocked=False)
    site, cfg = payload["site"], config["site"]
    if 'site_intent' in config:
        from aidd_docking.preparation.pocket import bind_fixed_site
        refs={a.kind:a for a in prepared.pair.artifacts}
        fixed=bind_fixed_site(checked_bytes(refs['receptor_source_pdb'],prepared.root),config['site_intent'],refs['receptor_pdbqt'].sha256)
        if fixed.to_dict()!=site:
            raise EntryError('ENTRY_SITE_INVALID','Post-preparation box or source-frame intent changed',stage='site',blocked=False)
    if any(site[key]!=cfg[other] for key,other in (("frame_id","frame_id"),("frame_source","frame_source"))) or (
        cfg['method']!='selected_residues' and site['site_source']!=cfg['method']):
        raise EntryError("ENTRY_SITE_INVALID", "Site method/frame differs from configuration", stage="site", blocked=False)
    if cfg["method"]=="explicit" and (site["center"]!=cfg["center"] or site["size"]!=cfg["size"]):
        raise EntryError("ENTRY_SITE_INVALID", "Explicit box differs from configuration", stage="site", blocked=False)
    if cfg["method"]=="reference_ligand" and site["padding"]!=cfg["padding"]:
        raise EntryError("ENTRY_SITE_INVALID", "Reference padding differs", stage="site", blocked=False)
    reference = config.get("reference")
    if reference is None:
        if value.reference is not None or payload["reference"] is not None:
            raise EntryError("ENTRY_SITE_INVALID", "No reference configured", stage="site", blocked=False)
    else:
        if (value.reference is None or value.reference.to_dict()!=payload["reference"] or
            value.reference.sha256!=config.get("input_normalization",{}).get("reference",{}).get("normalized_sha256",reference["sha256"]) or site["reference_format"]!=reference["format"] or
            site["reference_frame_id"]!=reference["frame_id"] or site["reference_frame_source"]!=reference["frame_source"]):
            raise EntryError("ENTRY_SITE_INVALID", "Reference binding differs from configured evidence", stage="site", blocked=False)
        checked_bytes(value.reference, value.reference_root)
    return payload


def validate_execution(value, bound, run_dir, kind):
    from aidd_docking.core.artifacts import ArtifactRef
    if not isinstance(value, Executed) or not isinstance(value.execution, ArtifactRef):
        raise EntryError("ENTRY_EXECUTION_RECEIPT_INVALID", "Require Executed/execution ArtifactRef", stage="docking", blocked=False)
    if value.execution.relative_path!="execution.json":
        raise EntryError("ENTRY_EXECUTION_RECEIPT_INVALID", "Receipt must be execution.json at the ACTUAL run root", stage="docking", blocked=False)
    if kind!="retained_replay" and Path(value.directory)!=run_dir/"docking":
        raise EntryError("ENTRY_EXECUTION_RECEIPT_INVALID", "New native execution must remain under docking", stage="docking", blocked=False)
    observed = {}
    try:
        receipt = read_file(Path(value.directory)/"execution.json")
        # Bind the exact bytes parsed below, not a separate second read.
        actual = {"role":"execution", "path":str(Path(value.directory)/"execution.json"),
                  "sha256":sha(receipt), "size_bytes":len(receipt)}
        observed["persisted_execution_reference"] = actual
        record = loads(receipt)
        observed["persisted_execution_record"] = record
        if (actual["sha256"]!=value.execution.sha256 or len(receipt)!=value.execution.size_bytes or
            actual["size_bytes"]!=len(receipt) or record!=value.execution_record or
            record["schema_id"]!="aidd-native-vina-execution-v1" or record["status"]!="completed" or
            record["job"]!=bound.expected_job.to_dict() or record["expected_job"]!=bound.expected_job.to_dict() or
            record["process_completed"] is not True or record["output_qc_pass"] is not True):
            raise ValueError("Native result/actual persisted execution_record/job disagree")
        if kind == 'native' or 'grid_policy' in record:
            from aidd_docking.backends.vina import validate_native_grid_policy, require_vina_grid_box
            validate_native_grid_policy(record.get('grid_policy'))
            require_vina_grid_box(tuple(float(getattr(bound.expected_job,'box_'+a)) for a in 'xyz'))
        return record
    except (OSError, ValueError, TypeError, KeyError) as exc:
        raise EntryError("ENTRY_EXECUTION_RECEIPT_INVALID", str(exc), stage="docking", blocked=False,
                         evidence=observed) from exc


def validate_bundle(value, execution, run_dir, kind):
    from aidd_docking.results import ResultBundle
    from aidd_docking.results.bundle import BUNDLE_FILES
    if not isinstance(value, ResultBundle) or (kind!="retained_replay" and Path(value.directory)!=run_dir/"results"):
        raise EntryError("ENTRY_RESULTS_INVALID", "Require actual ResultBundle at the declared directory", stage="results", blocked=False)
    directory = Path(value.directory)
    if {p.name for p in directory.iterdir()}!=set(BUNDLE_FILES):
        raise EntryError("ENTRY_RESULTS_INVALID", "Result delivery must contain exactly the seven public files", stage="results", blocked=False)
    provenance = loads(read_file(directory/"provenance.json"))
    qc = loads(read_file(directory/"qc.json"))
    failures = loads(read_file(directory/"failures.json"))
    if (provenance!=value.provenance or qc!=value.qc or failures!=list(value.failures) or
        provenance["execution_reference"]!=execution.execution.to_dict() or
        provenance["parameters"]!=execution.execution_record["job"] or
        provenance["pose_count"]!=execution.execution_record["qc"]["pose_count"] or
        provenance["pose_count"]!=qc["pose_count"] or provenance["delivery_status"]!=qc["delivery_status"] or
        provenance["delivery_status"] not in {"completed","completed_with_unassessed_checks","completed_with_qc_failures"}):
        raise EntryError("ENTRY_RESULTS_INVALID", "Bundle/receipt counts, status or metadata disagree", stage="results", blocked=False)
    inventory = provenance["outputs"]
    if len(inventory)!=6 or {item["relative_path"] for item in inventory}!=set(BUNDLE_FILES)-{"provenance.json"}:
        raise EntryError("ENTRY_RESULTS_INVALID", "Bundle inventory must cover all six data files exactly once", stage="results", blocked=False)
    for item in inventory:
        if item["relative_path"] not in set(BUNDLE_FILES)-{"provenance.json"}:
            raise EntryError("ENTRY_RESULTS_INVALID", "Unexpected output inventory path", stage="results", blocked=False)
        current = binding(directory/item["relative_path"], "bundle", item["sha256"])
        if current["size_bytes"]!=item["size_bytes"]:
            raise EntryError("ENTRY_RESULTS_INVALID", "Bundle byte count differs", stage="results", blocked=False)
    pose = binding(directory/"poses.pdbqt", "poses", execution.execution_record["pose_sha256"])
    if not pose["size_bytes"]:
        raise EntryError("ENTRY_RESULTS_INVALID", "No retained poses", stage="results", blocked=False)
    return provenance
