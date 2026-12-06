"""One orchestration for Python and CLI; planning never invokes stage adapters."""
from __future__ import annotations

from datetime import datetime, timezone
import os
from pathlib import Path
from time import monotonic

from ._io import EntryError, binding, encode, evidence_snapshot, loads, plain_path, read_file, recheck_binding, sha
from .config import EntryConfig, load_config
from .stages import (
    EntryAdapters, artifact, production_adapters, validate_prepared, validate_bound,
    validate_execution, validate_bundle, returned_snapshot, Executed,
)

STAGES = ("inputs", "preparation", "site", "docking", "results")


def _destination(run_dir, cfg):
    path = plain_path(str(run_dir), Path.cwd())
    if path.exists():
        raise EntryError("ENTRY_RUN_DIR_EXISTS", "Use a nonexistent run directory")
    if not path.parent.is_dir():
        raise EntryError("ENTRY_RUN_PARENT_INVALID", "Run directory parent must already be an unsymlinked directory")
    for item in cfg["bindings"]:
        source = Path(item["path"])
        if path==source or path in source.parents or source in path.parents:
            raise EntryError("ENTRY_PATH_ALIAS", "Run directory aliases an input/config path")
    return path


def _plan(config, path):
    cfg = config.data
    result = {"schema_id":"aidd-entry-plan-v1", "status":"planned", "mode":"plan",
            "config_sha256":cfg["config_sha256"], "run_dir":str(path), "inputs":cfg["bindings"],
            "job":cfg["job"], "site":cfg["site"], "vina":cfg["vina"],
            "execution_authorized":cfg["authorization"]["allow_execute"],
            "required_confirmations":{"box":cfg["site"]["confirmed"],
                "receptor_modeled_state":cfg["receptor"]["state"]["ionization_confirmed"],
                "ligand_modeled_state":cfg["ligand"]["state"]["confirmed"]},
            "stages":[{"stage":name,"status":"planned","scientific_assessment":"not_assessed"} for name in STAGES],
            "child_processes_started":0,"native_probe_attempts":0,"native_docking_spawn_attempts":0,
            "run_directory_created":False,
            "capabilities":{"receptor":"already-selected standard-protein PDB; existing strict/approved-plan API",
                "ligand":"SMILES/2D-SDF/trusted3D SDF; existing chemical inspection deferred to execution",
                "native":"Vina1.2.7 declared only, not searched/probed",
                "generation":"existing fixed policy only, never invoked by plan"},
            "limitations":cfg["limitations"],
            "selection_record":cfg["selection_record"],
            "input_normalization":cfg.get("input_normalization",{}),
            "claim":"Read-only schema/path/hash plan; no chemical, box-geometry, dependency or native acceptance"}
    if 'site_intent' in cfg:
        result.update(site_intent=cfg['site_intent'],site_preparation=cfg['site_preparation'],
            claim='Source-bound geometry and static receptor decisions only; no chemical/native/method acceptance')
        result['capabilities']['receptor']='source-site-first diagnosis; existing strict or explicit atom/fragment-end repair, no loop generation'
        if cfg['site_preparation']['blockers']: result['status']='blocked'
    if 'complex_intake' in cfg:
        result['complex_intake']=cfg['complex_intake']
        result['capabilities']['receptor']='explicit original-complex model/chains/dry selection; chemical mapping deferred to inputs'
    return result


def _now():
    return datetime.now(timezone.utc).isoformat()


class _Record:
    def __init__(self, directory, data):
        self.directory, self.data, self.previous = directory, data, None
        info = directory.stat()
        self.identity = (info.st_dev, info.st_ino)

    def guard(self):
        current = plain_path(str(self.directory), self.directory.parent)
        info = current.stat()
        if current!=self.directory or (info.st_dev,info.st_ino)!=self.identity:
            raise EntryError("ENTRY_PATH_CHANGED", "Owned run directory identity changed", stage="record", blocked=False)

    def write(self, relative, data):
        self.guard()
        target = plain_path(relative, self.directory)
        if not target.is_relative_to(self.directory):
            raise EntryError("ENTRY_PATH_ALIAS", "Entry output escaped owned directory", stage="record", blocked=False)
        fd = os.open(target, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o600)
        with os.fdopen(fd, "wb") as stream:
            stream.write(data)

    def mkdir(self, relative):
        self.guard()
        path = plain_path(relative, self.directory)
        path.mkdir(mode=0o700)

    def save(self):
        try:
            self.guard()
            if self.previous is not None and sha(read_file(self.directory/"run.json"))!=self.previous:
                raise EntryError("ENTRY_RECORD_CHANGED", "Owned run.json was changed externally", stage="record", blocked=False)
            data = encode(self.data)
            if self.previous is None:
                self.write("run.json", data)
            else:
                self.write(".run.json.next", data)
                self.guard()
                os.replace(self.directory/".run.json.next", self.directory/"run.json")
            self.previous = sha(data)
        except (OSError,ValueError) as exc:
            raise EntryError("ENTRY_RUN_RECORD_WRITE_FAILED", str(exc), stage="record", blocked=False,
                             evidence={"in_memory_run_record":self.data,"persistence_completed":False}) from exc


class _Stopped(Exception):
    pass


def _request(config, root):
    from aidd_docking.preparation import PreparationRequest
    cfg = config.data
    receptor = artifact(root/"inputs/receptor.pdb", "inputs/receptor.pdb", "source")
    normalized=cfg.get('input_normalization',{}).get('ligand')
    ligand_path='inputs/ligand_normalized.sdf' if normalized is not None else 'inputs/ligand.sdf'
    ligand = artifact(root/ligand_path, ligand_path, "source") if cfg["ligand"]["source_intent"]!="smiles" else None
    ligand_state=dict(cfg['ligand']['state'])
    if normalized is not None:ligand_state['source_sha256']=normalized['normalized_sha256']
    original = None
    selection = cfg.get('complex_intake', {}).get('selection', {})
    connectivity_selection = selection['selectors'] if 'scoring_selection' in selection else None
    if 'projection' in cfg['repair'] or connectivity_selection is not None:
        original = artifact(root/'inputs/complex_original.pdb', 'inputs/complex_original.pdb', 'original_complex')
    return PreparationRequest(**cfg["job"], receptor=receptor, ligand=ligand,
        source_intent=cfg["ligand"]["source_intent"], smiles=cfg["ligand"].get("smiles"), output_dir="preparation",
        receptor_state=cfg["receptor"]["state"], ligand_state=ligand_state,
        receptor_plan=cfg['site_preparation']['repair_plan'] if cfg['repair']['mode']=='pocket_aware' else cfg["repair"].get("plan"),
        site_intent=cfg.get('site_intent'), original_complex=original, connectivity_selection=connectivity_selection)


def run(config, run_dir, mode="plan", *, _adapters=None):
    """Plan returns a read-only dict; execute records stop-on-first-failure stages.

    _adapters is an explicit trusted TEST-ONLY seam, never user config. No installed
    CLI or real full-entry validation is implied by this implementation.
    """
    if type(mode) is not str or mode not in {"plan","execute","inputs"}:
        raise EntryError("ENTRY_MODE_INVALID", "Choose explicit plan, inputs or execute")
    if type(config) is EntryConfig:
        current = load_config(config.data["config_path"])
        if current.data!=config.data:
            raise EntryError("ENTRY_CONFIG_CHANGED", "Resolved config no longer matches its original file")
        config = current
    else:
        config = load_config(config)
    cfg = config.data
    path = _destination(run_dir, cfg)
    plan = _plan(config, path)
    if mode=="plan":
        return plan
    from aidd_docking.core.authorization import AuthorizationPolicy, require_execute_authorized
    policy = AuthorizationPolicy(allow_execute=cfg["authorization"]["allow_execute"])
    # No mkdir, staging, scientific imports, native probe or test callback before
    # all explicit execution/box/modeled-state gates.
    require_execute_authorized(policy)
    if cfg["site"]["confirmed"] is not True:
        raise EntryError("ENTRY_BOX_CONFIRMATION_REQUIRED", "Confirm the declared box before executing", stage="site")
    if cfg["receptor"]["state"]["ionization_confirmed"] is not True or cfg["ligand"]["state"]["confirmed"] is not True:
        raise EntryError("ENTRY_STATE_REVIEW_REQUIRED", "Declare/confirm the modeled chemical states; no automatic choice", stage="preparation")
    if cfg.get('site_preparation',{}).get('blockers'):
        first=cfg['site_preparation']['blockers'][0]
        raise EntryError(first['code'],first['minimum_needed_input'],stage='site_preparation')
    native_attempts = {"probe_spawn_attempts":"UNKNOWN", "docking_spawn_attempts":"UNKNOWN",
        "source":"production docking callback entered; no trusted completion observation",
        "confidence":"unknown"}

    def runner_returned():
        native_attempts.update(probe_spawn_attempts=1, docking_spawn_attempts=1,
            source="entry.stages.dock_stage observed NativeVinaRunner.run_job return normally",
            confidence="runner_completion_contract",
            basis="existing runner has one probe and one docking attempt before normal return; not independent process verification")

    if _adapters is None:
        adapters = production_adapters(_on_runner_return=runner_returned)
    else:
        if (type(_adapters) is not EntryAdapters or _adapters.kind not in {"synthetic","retained_replay"} or
            any(not callable(getattr(_adapters,key)) for key in ("prepare","bind","dock","deliver")) or
            type(_adapters.anchors) is not tuple or (_adapters.kind=="retained_replay" and not _adapters.anchors)):
            raise EntryError("ENTRY_TEST_ADAPTER_INVALID", "Supply explicit complete test-only adapters and replay anchors")
        adapters = _adapters
    anchors = []
    for item in adapters.anchors:
        if type(item) is not dict or set(item)!={"role","path","sha256","size_bytes"}:
            raise EntryError("ENTRY_TEST_ADAPTER_INVALID", "Replay anchors must be explicit file bindings")
        recheck_binding(item)
        if Path(item["path"])==path or path in Path(item["path"]).parents:
            raise EntryError("ENTRY_PATH_ALIAS", "Replay source aliases the new run directory")
        anchors.append(dict(item))
    config.recheck()
    _destination(run_dir, cfg).mkdir(mode=0o700)
    started = monotonic()
    data = {"schema_id":"aidd-entry-run-v1","mode":mode if mode=="inputs" else "execute","evidence_kind":"inputs_only" if mode=="inputs" else adapters.kind,
            "status":"running","run_dir":str(path),"started_at":_now(),"finished_at":None,"wall_seconds":None,
            "config_sha256":cfg["config_sha256"],"authorization":policy.to_dict(),"failures":[],
            "replay_sources":anchors,"native_probe_attempts":0,"native_docking_spawn_attempts":0,
            "native_attempts_evidence":{"confidence":"not_attempted" if adapters.kind=="native" else "test_adapter_contract",
                "source":"native docking callback not entered" if adapters.kind=="native" else "explicit nonnative test seam; historical counts are separate claims"},
            "stages":{s:{"status":"not_attempted","started_at":None,"finished_at":None,"wall_seconds":None,
                         "scientific_assessment":"not_assessed"} for s in STAGES},
            "claim":"Orchestration/software evidence only; stage completion is not chemical/method acceptance"}
    staged_bindings=[]
    record = _Record(path, data)
    record.save()

    def returned(name, callback):
        value = callback()
        target = data["stages"][name]
        target["returned_evidence"] = {"source":"adapter_return", "validation_status":"unvalidated",
                                       "accepted_for_downstream":False,
                                       "snapshot":returned_snapshot(value)}
        if name=="docking" and type(value) is Executed and type(value.execution_record) is dict:
            target["reported_native_attempts"] = {
                "source":"adapter-returned execution_record; claims only, not actual current native counts",
                "confidence":"unvalidated_report",
                "snapshot":evidence_snapshot({k:value.execution_record.get(k,"UNKNOWN")
                    for k in ("probe_spawn_attempts","docking_spawn_attempts")})}
        return value

    def checked(name, validator):
        captured = data["stages"][name]["returned_evidence"]
        try:
            value = validator()
        except Exception:
            captured["validation_status"] = "rejected"
            raise
        captured["validation_status"] = "validated"
        return value

    def retain_native_attempts():
        data["native_probe_attempts"] = native_attempts["probe_spawn_attempts"]
        data["native_docking_spawn_attempts"] = native_attempts["docking_spawn_attempts"]
        data["native_attempts_evidence"] = dict(native_attempts)

    def step(name, function):
        target = data["stages"][name]
        stamp = monotonic()
        target.update(status="running", started_at=_now())
        record.save()
        try:
            config.recheck()
            for staged in staged_bindings:recheck_binding(staged)
            for anchor in anchors:
                recheck_binding(anchor)
            if adapters.kind=="native" and name=="docking":
                retain_native_attempts()
            value, details = function()
            record.guard()
            config.recheck()
            for staged in staged_bindings:recheck_binding(staged)
            for anchor in anchors:
                recheck_binding(anchor)
            if "returned_evidence" in target:
                target["returned_evidence"]["accepted_for_downstream"] = True
            target.update(status="replayed" if adapters.kind=="retained_replay" and name!="inputs" else "completed", details=details)
        except Exception as exc:
            captured = evidence_snapshot(getattr(exc,"evidence",{}))
            evidence = captured["value"]
            failure = {"code":getattr(exc,"code","ENTRY_STAGE_FAILED"),"stage":getattr(exc,"stage",name),
                       "entry_stage":name,"message":str(exc) or type(exc).__name__}
            state = "blocked" if getattr(exc,"blocked",False) else "failed"
            target.update(status=state, failure=failure, upstream_evidence=evidence,
                          upstream_evidence_capture={k:v for k,v in captured.items() if k!="value"},
                          upstream_evidence_confidence="exception_report; not validated by entry")
            raw_evidence = getattr(exc,"evidence",{})
            if name=="docking" and type(raw_evidence) is dict:
                target["exception_reported_native_attempts"] = {
                    "source":"exception evidence; claims only, not actual current native counts",
                    "confidence":"unvalidated_report",
                    "snapshot":evidence_snapshot({k:raw_evidence.get(k,"UNKNOWN")
                        for k in ("probe_spawn_attempts","docking_spawn_attempts")})}
            if adapters.kind=="native" and name=="docking":
                retain_native_attempts()
            data["failures"].append(failure)
            target.update(finished_at=_now(), wall_seconds=max(0.,monotonic()-stamp))
            data["status"] = state
            record.save()
            raise _Stopped from exc
        target.update(finished_at=_now(), wall_seconds=max(0.,monotonic()-stamp))
        if adapters.kind=="native" and name=="docking":
            retain_native_attempts()
        record.save()
        return value

    def inputs():
        nonlocal cfg
        record.write("config.resolved.json", encode(cfg))
        record.write("plan.json", encode(plan))
        record.mkdir("inputs")
        names = {"config":"config.toml","receptor":"receptor.pdb","ligand":"ligand.sdf","repair":"repair_plan.json",
                 "reference":"reference."+cfg.get("reference",{}).get("format","sdf"),
                 "receptor_original":"receptor_original.pdb",
                 "complex_source":"complex_original.pdb","complex_authority":"reference_authority.sdf"}
        for item in cfg["bindings"]:
            record.write("inputs/"+names[item["role"]], recheck_binding(item))
            staged_bindings.append(binding(path/"inputs"/names[item["role"]],item["role"],item["sha256"]))
        if 'complex_intake' in cfg:
            from .intake import materialize_complex
            cfg,generated=materialize_complex(cfg)
            for name,content in generated.items():
                record.write('inputs/'+name,content)
                staged_bindings.append(binding(path/'inputs'/name,'complex_generated:'+name,sha(content)))
            record.write('inputs/intake.json',encode(cfg['complex_intake']))
            staged_bindings.append(binding(path/'inputs/intake.json','complex_intake'))
            record.write('config.effective.json',encode(cfg))
            staged_bindings.append(binding(path/'config.effective.json','effective_config'))
            data['complex_intake']=cfg['complex_intake']
        # Required normalized copies are integrity-bearing, never auxiliary.
        from aidd_docking.preparation.sdf_format import normalize_sdf_format, check_normalized_sdf
        normalization=[]
        for role,recipe in cfg.get('input_normalization',{}).items():
            original=read_file(path/'inputs'/names[role])
            normalized,actual=normalize_sdf_format(original)
            check_normalized_sdf(original,normalized,recipe)
            if actual!=recipe:raise EntryError('ENTRY_INPUT_CHANGED','Formatting recipe changed',stage='inputs')
            name='inputs/'+role+'_normalized.sdf'
            record.write(name,normalized)
            staged_bindings.append(binding(path/name,role+"_normalized",recipe["normalized_sha256"]))
            normalization.append({'role':role,'original':artifact(path/'inputs'/names[role],'inputs/'+names[role],role+'_original').to_dict(),
                'normalized':artifact(path/name,name,role+'_normalized').to_dict(),'format':recipe})
        if normalization:
            record.write('inputs/normalization.json',encode(normalization))
            staged_bindings.append(binding(path/'inputs/normalization.json','input_normalization'))
        # Capture lightweight treatment bookkeeping before entering preparation.
        # A missing optional sidecar is a warning; input/owned-directory integrity
        # checks still run and may never be downgraded to bookkeeping warnings.
        selection=dict(cfg['selection_record'],phase='before_preparation',recorded_at=_now(),sidecar_written=False)
        try:
            record.write('inputs/selection.json',encode(dict(selection,sidecar_written=True)))
            selection['sidecar_written']=True
        except OSError as exc:
            selection['status']='not_assessed'
            selection['warnings']=selection['warnings']+['Optional selection sidecar not written: '+type(exc).__name__]
        data['selection_record']=selection
        return _request(EntryConfig(encode(cfg).decode()) if "complex_intake" in cfg else config,path), {"sources":cfg["bindings"],"copies_directory":str(path/"inputs"),
                                      'selection_record':selection,'input_normalization':normalization}

    def preparation():
        prepared = returned("preparation", lambda: adapters.prepare(request, root=path, authorization=policy))
        manifest = checked("preparation", lambda: validate_prepared(prepared, request, cfg, path, adapters.kind))
        details = {"actual_root":str(prepared.root),"request_digest":prepared.pair.request_digest,
                   "artifacts":[a.to_dict() for a in prepared.pair.artifacts],"warnings":manifest.get("warnings",[])}
        if adapters.kind=="retained_replay":
            record.mkdir("preparation");record.write("preparation/replay.json", encode(details))
        return prepared, details

    def site():
        bound = returned("site", lambda: adapters.bind(prepared, config=cfg, run_dir=path))
        payload = checked("site", lambda: validate_bound(bound, prepared, cfg, adapters.kind))
        record.mkdir("site")
        record.write("site/site_handoff.json", encode(payload))
        record.write("site/expected_job.json", encode(bound.expected_job.to_dict()))
        return bound, {"actual_preparation_root":str(prepared.root),"site_handoff_digest":payload["self_digest"],
                       "expected_job":bound.expected_job.to_dict(),"checks":payload["checks"]}

    def docking():
        execution = returned("docking", lambda: adapters.dock(bound, authorization=policy,
            executable=cfg["vina"].get("executable"), run_dir=path))
        receipt = checked("docking", lambda: validate_execution(execution, bound, path, adapters.kind))
        details = {"actual_run_root":str(execution.directory),"execution_reference":execution.execution.to_dict(),
                   "native_record_wall_seconds":receipt.get("wall_seconds","UNKNOWN"),
                   "native_record_source":"unmodified actual execution.json; not current orchestration timing"}
        if adapters.kind=="retained_replay":
            record.mkdir("docking");record.write("docking/replay.json", encode(details))
        return execution, details

    def results():
        bundle = returned("results", lambda: adapters.deliver(bound, execution, config=cfg,
            authorization=policy, run_dir=path))
        provenance = checked("results", lambda: validate_bundle(bundle, execution, path, adapters.kind))
        copied = False
        if adapters.kind=="retained_replay" and Path(bundle.directory)!=path/"results":
            record.mkdir("results")
            from aidd_docking.results.bundle import BUNDLE_FILES
            for name in BUNDLE_FILES:
                record.write("results/"+name, read_file(Path(bundle.directory)/name))
            copied = True
        data["failures"].extend(dict(item, entry_stage="results") for item in bundle.failures)
        return bundle, {"actual_bundle_root":str(bundle.directory),"retained_files_copied_for_comparison":copied,
                        "pose_count":provenance["pose_count"],"delivery_status":provenance["delivery_status"],
                        "original_execution_reference":provenance["execution_reference"]}

    try:
        request = step("inputs", inputs)
        if mode=="inputs":
            data['status']='inputs_completed'
            data['preparation_attempted']=False
        else:
            prepared = step("preparation", preparation)
            bound = step("site", site)
            execution = step("docking", docking)
            bundle = step("results", results)
            data["status"] = "replayed" if adapters.kind=="retained_replay" else bundle.provenance["delivery_status"]
    except _Stopped:
        pass
    data.update(finished_at=_now(), wall_seconds=max(0.,monotonic()-started))
    record.save()
    return loads(encode(data))
