"""Checked, read-only native-run consumption and exclusive result publication."""
from __future__ import annotations

import csv
from dataclasses import replace
import io
import json
import math
import os
from pathlib import Path
import stat
from importlib.metadata import version, PackageNotFoundError

from aidd_docking.backends.contracts import BackendJob
from aidd_docking.backends.vina import (
    render_vina_config, render_native_vina_config, resolve_seed, validate_native_grid_policy,
)
from aidd_docking.backends.vina_native import SUPPORTED_VINA_VERSION, validate_vina_output
from aidd_docking.core.artifacts import ArtifactRef
from aidd_docking.core.authorization import require_execute_authorized
from aidd_docking.core.digests import sha256_bytes
from aidd_docking.preparation.contracts import ReadyPair, PreparationError
from aidd_docking.preparation.meeko_adapter import parse_pdbqt
from aidd_docking.preparation.workflow import read_checked_manifest, read_checked_site_handoff, safe_path
from ._chemistry import (
    chem, authoritative, validate_mapping, check_pose_remarks, materialize,
    read_sdf, chemical_key,
)
from ._geometry import bond_reference, pose_qc, frame_check, no_fit_rmsd, unobserved_model_context
from .contracts import (
    ResultBundle, ResultDeliveryError, CommonFrame, check, reduce_checks,
    BOND_DEVIATION_ANGSTROM, RECEPTOR_CONTACT_ANGSTROM, MAX_SYMMETRY_MATCHES,
)

MAX_INPUT_BYTES = 16*1024*1024
BUNDLE_FILES = ("poses.pdbqt", "poses.sdf", "scores.csv", "qc.json", "provenance.json", "failures.json", "README.md")
CHECKS = ("identity", "stereo", "bond_lengths", "box", "receptor_contact")


def _json(value):
    return (json.dumps(value,indent=2,sort_keys=True,allow_nan=False,ensure_ascii=False)+"\n").encode("utf-8")


def _loads(data):
    def unique(pairs):
        value={}
        for key,item in pairs:
            if key in value:
                raise ValueError("Duplicate JSON field")
            value[key]=item
        return value
    def nonfinite(value):
        raise ValueError("Nonfinite JSON constant: "+value)
    return json.loads(data,object_pairs_hook=unique,parse_constant=nonfinite)


def _root(path):
    value=Path(path).absolute()
    if not value.is_dir() or any(p.is_symlink() for p in (value,*value.parents)):
        raise ResultDeliveryError("RESULT_PATH_INVALID","Existing, unsymlinked roots required",stage="inputs")
    return value


def _read(root,relative):
    path=safe_path(root,relative)
    fd=os.open(path,os.O_RDONLY|os.O_NOFOLLOW|os.O_NONBLOCK)
    try:
        value=os.fstat(fd)
        if not stat.S_ISREG(value.st_mode) or value.st_nlink!=1 or value.st_size>MAX_INPUT_BYTES:
            raise ValueError("Input must be one regular single-link file within16 MiB")
        data=bytearray()
        while len(data)<=MAX_INPUT_BYTES:
            chunk=os.read(fd,min(65536,MAX_INPUT_BYTES+1-len(data)))
            if not chunk:
                break
            data.extend(chunk)
        if len(data)>MAX_INPUT_BYTES:
            raise ValueError("Input grew beyond size bound")
        return bytes(data)
    finally:
        os.close(fd)


def _capture(root,relative,role,snapshots,*,expected_sha256=None):
    data=_read(root,relative)
    if expected_sha256 is not None and sha256_bytes(data)!=expected_sha256:
        raise ValueError("Input SHA256 differs: "+role)
    snapshots.append((root,relative,data,role))
    return data


def _snapshot(pair,preparation_root,run_root,execution,expected_job,reference,reference_root):
    if not isinstance(pair,ReadyPair) or not isinstance(expected_job,BackendJob) or not isinstance(execution,ArtifactRef):
        raise ValueError("Require ReadyPair, independently trusted BackendJob and execution ArtifactRef")
    if execution.relative_path!="execution.json":
        raise ValueError("Execution reference must select fixed run_root/execution.json")
    expected=BackendJob.from_dict(expected_job.to_dict())
    manifest=read_checked_manifest(pair,preparation_root)
    refs={a.kind:a for a in pair.artifacts}
    snapshots=[]
    data={}
    for kind,ref in refs.items():
        content=_capture(preparation_root,ref.relative_path,"preparation:"+kind,snapshots,expected_sha256=ref.sha256)
        if len(content)!=ref.size_bytes:
            raise ValueError("Preparation artifact byte count differs")
        data[kind]=content
    raw=_capture(run_root,"execution.json","native_execution",snapshots,expected_sha256=execution.sha256)
    if len(raw)!=execution.size_bytes:
        raise ValueError("Execution byte count differs from externally supplied reference")
    record=_loads(raw)
    if (record["schema_id"]!="aidd-native-vina-execution-v1" or record["job"]!=expected.to_dict() or
        record["expected_job"]!=expected.to_dict() or record["executable"]["version"]!=SUPPORTED_VINA_VERSION or
        record["process_completed"] is not True or record["docking_spawn_attempts"]!=1 or
        record["probe_spawn_attempts"]!=1 or record["status"] not in {"completed","failed"}):
        raise ValueError("Native execution/job/version/completion relationship differs")
    if record["spawn"]["returncode"]!=0 or record["spawn"]["timed_out"] or record["spawn"]["violation"] is not None:
        raise ValueError("Native process completion contradicts spawn evidence")
    argv=[record["executable"]["path"],"--config","results/vina_config.txt","--out","results/vina_out.pdbqt"]
    if record["argv"]!=argv or record["spawn"]["argv"]!=argv:
        raise ValueError("Native argv differs from fixed config/output layout")
    wall=record.get("wall_seconds","UNKNOWN")
    if wall!="UNKNOWN" and (type(wall) not in (int,float) or not math.isfinite(wall) or wall<0):
        raise ValueError("Invalid retained wall_seconds; never infer replacement timing")
    companion=_loads(_capture(run_root,"site_handoff.json","site_handoff",snapshots))
    companion=read_checked_site_handoff(pair,preparation_root,companion,expected_job=expected)
    if record["site_handoff_digest"]!=companion["self_digest"]:
        raise ValueError("Execution/site companion digest differs")
    retained_expected=_loads(_capture(run_root,"expected_job.json","retained_expected_job",snapshots))
    if retained_expected!=expected.to_dict():
        raise ValueError("Retained wire differs from independent expected_job")
    for name in ("receptor","ligand"):
        binding=record["inputs"][name]
        ref=refs[name+"_pdbqt"]
        if binding["artifact"]!=ref.to_dict() or binding["snapshot"]!=name+".pdbqt" or binding["sha256"]!=ref.sha256:
            raise ValueError("Run input binding differs from preparation manifest")
        content=_capture(run_root,name+".pdbqt","run_snapshot:"+name,snapshots,expected_sha256=ref.sha256)
        if content!=data[name+"_pdbqt"]:
            raise ValueError("Actual prepared/run input bytes differ")
    native=replace(expected,receptor_pdbqt="receptor.pdbqt",ligand_pdbqt="ligand.pdbqt",output_dir="results")
    config=_capture(run_root,"results/vina_config.txt","native_config",snapshots,expected_sha256=record["config_sha256"])
    # Missing profile means retained legacy bytes, not a newly observed grid.
    # Removing a new profile while keeping its spacing config also fails here.
    renderer = render_vina_config
    if 'grid_policy' in record:
        validate_native_grid_policy(record['grid_policy'])
        renderer = render_native_vina_config
    if config!=renderer(native,seed=resolve_seed(expected)[0]).encode("utf-8"):
        raise ValueError("Native config differs from retained job/renderer parameters")
    data["poses"]=_capture(run_root,"results/vina_out.pdbqt","native_poses",snapshots,expected_sha256=record["pose_sha256"])
    ref_data=None
    if reference is not None:
        if not isinstance(reference,ArtifactRef):
            raise ValueError("Reference must be a digest-bound ArtifactRef")
        ref_data=_capture(reference_root,reference.relative_path,"rmsd_reference",snapshots,expected_sha256=reference.sha256)
        if len(ref_data)!=reference.size_bytes:
            raise ValueError("Reference byte count differs")
    return manifest,record,companion,refs,data,ref_data,snapshots,wall


def _input_inventory(snapshots):
    return [{"role":role,"root_role":"preparation" if role.startswith("preparation:") else "reference" if role=="rmsd_reference" else "run",
             "relative_path":relative,"sha256":sha256_bytes(data),"size_bytes":len(data)}
            for _,relative,data,role in snapshots]


def _recheck(snapshots):
    for root,relative,data,role in snapshots:
        try:
            if _read(root,relative)!=data:
                raise ValueError("Input bytes differ")
        except (OSError,PreparationError,ValueError) as exc:
            raise ResultDeliveryError("RESULT_INPUT_CHANGED","Input changed during result construction: "+role,stage="inputs",
                                      evidence={"role":role,"expected_sha256":sha256_bytes(data)}) from exc


def _publish(destination,files,provenance):
    """Exclusive fixed files, inode guard and final provenance completion marker."""
    directory_created=False
    try:
        # Validate parents again just before mkdir; no symlinks/replacements followed.
        safe_path(destination.parent,destination.name)
        destination.mkdir(mode=0o700)
        directory_created=True
        identity=(destination.stat().st_dev,destination.stat().st_ino)
        payload=dict(files)
        provenance["outputs"]=[{"relative_path":name,"sha256":sha256_bytes(data),"size_bytes":len(data)} for name,data in sorted(files.items())]
        payload["provenance.json"]=_json(provenance)
        for name in [n for n in payload if n!="provenance.json"]+["provenance.json"]:
            if name not in BUNDLE_FILES:
                raise ValueError("Unexpected result filename")
            target=safe_path(destination,name)
            value=destination.stat()
            if (value.st_dev,value.st_ino)!=identity:
                raise ValueError("Output directory identity changed")
            fd=os.open(target,os.O_WRONLY|os.O_CREAT|os.O_EXCL|os.O_NOFOLLOW,0o600)
            with os.fdopen(fd,"wb") as stream:
                stream.write(payload[name])
    except (OSError,PreparationError,ValueError) as exc:
        code="RESULT_OUTPUT_EXISTS" if isinstance(exc,FileExistsError) and not directory_created else "RESULT_WRITE_FAILED"
        raise ResultDeliveryError(code,str(exc),stage="writing",evidence={"directory":str(destination),
                                  "delivery_status":"failed","partial_directory_may_exist":directory_created}) from exc


def _readme(case_id,job_id,status,count,limitations,*,failure=None,receptor_warnings=(),projection_note=None,disulfide_note=None):
    text=(f"# 对接结果交付包：{case_id} / {job_id}\n\n"
          f"交付状态：`{status}`。保留构象数：{count}。以 provenance.json 为完整交付标记。\n\n"
          "num_modes 是最多请求的构象数，不保证全部生成。能量窗口（energy_range）、不同构象筛选和搜索结果可能使实际数量更少。"
          "少于上限本身不代表失败；仍须有非空、完整且通过既定检查的输出，失败构象及其诊断继续保留。\n\n"
          "poses.pdbqt 是原始构象字节副本；poses.sdf 使用权威化学结构的键级、形式电荷和原子编号，"
          "重原子和已有极性氢坐标来自构象，只补缺失的非极性氢。失败构象不删除。\n\n"
          "scores.csv 列出 Vina 打分、原位重原子对称 RMSD 和各项质检。打分不代表实验亲和力；"
          "RMSD 不作叠合，也没有本轮通过阈值，未满足化学状态/坐标系条件时写 not_assessed。\n\n"
          "键长筛查使用权威 SDF 的逐键长度，允许偏差0.25 Å；构建氢相关结果依赖几何模型。"
          "受体重原子最短距离2.2 Å 只是粗筛假设，不是相互作用或受体适用性结论。"
          "盒子沿用原任务，边界容差0.001 Å及1e-9 Å算术误差。详细理由见 qc.json。\n\n"
          "受体适用性与配体质子化状态未在交付阶段确定。缺失检查不等于通过；"
          "本包不构成药化审查、姿态正确性或方法验证。原始耗时缺失时保留 UNKNOWN。\n")
    if projection_note:
        text+="\n**评分受体的末端处理**\n\n"+projection_note+"\n"
    if disulfide_note:
        text+="\n**受体二硫键**\n\n"+disulfide_note+"\n"
    if receptor_warnings:
        text+="\n**未观测受体模型：口袋几何存在不确定性。**\n"+"".join("\n- "+item+"\n" for item in receptor_warnings)
    if limitations:
        text+="\n输入限制：\n"+"".join("\n- "+item+"\n" for item in limitations)
    if failure:
        text+="\n**交付失败**："+failure+"。未生成完整 SDF/评分表，不能将此目录视为完整交付。\n"
    return text.encode("utf-8")


def _scores(poses):
    stream=io.StringIO(newline="")
    writer=csv.writer(stream,lineterminator="\n")
    writer.writerow(["rank","vina_affinity_kcal_mol","rmsd_angstrom","rmsd_status",*CHECKS,"pose_status"])
    for pose in poses:
        rmsd=pose["rmsd"]
        writer.writerow([pose["rank"],pose["vina_affinity_kcal_mol"],rmsd["value_angstrom"] if rmsd["status"]=="pass" else "not_assessed",
                         rmsd["status"],*(pose["checks"][name]["status"] for name in CHECKS),pose["status"]])
    return stream.getvalue().encode("utf-8")


def _sdf(molecules):
    Chem=chem()
    stream=io.StringIO()
    writer=Chem.SDWriter(stream)
    try:
        for mol in molecules:
            writer.write(mol)
        writer.flush()
        data=stream.getvalue().encode("utf-8")
        parsed=list(Chem.ForwardSDMolSupplier(io.BytesIO(data),sanitize=True,removeHs=False,strictParsing=True))
        if len(parsed)!=len(molecules):
            raise ValueError("Serialized SDF record count differs")
        for before,after in zip(molecules,parsed):
            if after is None:
                raise ValueError("Serialized SDF cannot be read")
            atoms=lambda mol:[(a.GetAtomicNum(),a.GetFormalCharge()) for a in mol.GetAtoms()]
            bonds=lambda mol:sorted((*sorted((b.GetBeginAtomIdx(),b.GetEndAtomIdx())),str(b.GetBondType())) for b in mol.GetBonds())
            if atoms(before)!=atoms(after) or bonds(before)!=bonds(after):
                raise ValueError("Serialized SDF changed authoritative atoms/bonds/charge")
            if any(tuple(before.GetConformer().GetAtomPosition(i))!=tuple(after.GetConformer().GetAtomPosition(i))
                   for i in range(before.GetNumAtoms())):
                raise ValueError("Serialized SDF changed pose coordinates")
        return data
    except (ValueError,RuntimeError,TypeError) as exc:
        raise ResultDeliveryError("RESULT_SERIALIZATION_FAILED",str(exc),stage="serialization") from exc
    finally:
        writer.close()


def deliver_results(pair, *, preparation_root, run_root, execution, expected_job,
                    output_root, output_dir, reference=None, reference_root=None,
                    common_frame: CommonFrame | None=None, limitations=(), authorization=None):
    """Deliver retained native poses; never run a backend or prepare a molecule.

    The caller independently retains execution's ArtifactRef and expected_job;
    matching hashes/self-digests check consistency, not authenticity. RDKit
    geometry-only H completion/RMSD and file writes require core authorization.
    Filesystem/hash/job input refusals create no output. Once bound input is available,
    chemistry/parser fatality publishes raw poses + explicit FAILED evidence,
    without a pretend SDF/scores file, then raises ResultDeliveryError.
    """
    require_execute_authorized(authorization)
    try:
        preparation_root,run_root,output_root=map(_root,(preparation_root,run_root,output_root))
        reference_root=_root(reference_root) if reference_root is not None else preparation_root
        destination=safe_path(output_root,output_dir)
        if destination.exists():
            raise ResultDeliveryError("RESULT_OUTPUT_EXISTS","Use a fresh result directory",stage="writing")
        if not destination.parent.is_dir() or any(ord(c)<32 or ord(c)==127 for c in output_dir):
            raise ValueError("Fresh directory parent must exist and path must have no controls")
        if type(limitations) not in (tuple,list) or any(type(v) is not str or not v.strip() for v in limitations):
            raise ValueError("Input limitations must be explicit nonempty strings")
        snapshot=_snapshot(pair,preparation_root,run_root,execution,expected_job,reference,reference_root)
        manifest,record,companion,refs,data,ref_data,snapshots,wall=snapshot
        for root,relative,_,_ in snapshots:
            source=root/relative
            if source==destination or source.is_relative_to(destination) or destination.is_relative_to(source):
                raise ValueError("Result destination aliases immutable inputs")
    except ResultDeliveryError:
        raise
    except (OSError,PreparationError,ValueError,TypeError,KeyError,AttributeError) as exc:
        raise ResultDeliveryError("RESULT_INPUT_INVALID",str(exc),stage="inputs") from exc
    try:
        rdkit_version=version("rdkit")
    except PackageNotFoundError:
        rdkit_version="not_installed"
    provenance={"schema_id":"aidd-result-provenance-v1","delivery_status":"failed",
                "case_id":pair.case_id,"job_id":pair.job_id,"inputs":_input_inventory(snapshots),
                "execution_reference":execution.to_dict(),"preparation_manifest_reference":refs["preparation_manifest"].to_dict(),
                "request_digest":pair.request_digest,"site_handoff_digest":companion["self_digest"],
                "vina_version":record["executable"]["version"],"parameters":expected_job.to_dict(),
                "box":{name:expected_job.to_dict()[name] for name in ("center_x","center_y","center_z","box_x","box_y","box_z")},
                "wall_seconds":wall,"wall_seconds_source":"retained execution record only; missing historical time stays UNKNOWN",
                "seed":resolve_seed(expected_job)[0],"seed_source":expected_job.seed_source,
                "native_execution_status":record["status"],"native_process_completed":record["process_completed"],
                "native_output_qc_pass":record["output_qc_pass"],
                "assumptions":{"bond_deviation_angstrom":BOND_DEVIATION_ANGSTROM,"bond_reference":"explicit authoritative SDF per-bond lengths",
                               "receptor_heavy_contact_angstrom":RECEPTOR_CONTACT_ANGSTROM,"contact_scope":"coarse distance flag only",
                               "constructed_h":"RDKit pose-frame geometry only, no embedding or optimization; quantized0.0001 A",
                               "max_symmetry_matches":MAX_SYMMETRY_MATCHES},
                "input_limitations":list(limitations),"rdkit_version":rdkit_version,
                "claim_boundary":"engineering delivery/basic QC only; no medicinal-chemistry, receptor or method acceptance",
                "trust":"caller independently retains expected_job/execution reference; self hashes are not authentication"}
    if 'grid_policy' in record:
        provenance['grid_policy'] = dict(record['grid_policy'])
    unobserved=manifest.get("unobserved_model")
    receptor_warnings=unobserved["warnings"] if unobserved is not None else []
    if unobserved is not None:
        provenance["unobserved_receptor_model"]=unobserved
    projection = manifest.get("receptor_projection")
    projection_note = None
    if projection is not None:
        provenance["receptor_projection"] = projection
        projection_note = projection["note"]
    disulfides = manifest.get("receptor_disulfides")
    disulfide_note = None
    if disulfides is not None:
        provenance["receptor_disulfides"] = disulfides
        pairs = ['–'.join(endpoint['residue'] + ' SG' for endpoint in pair['endpoints'])
                 for pair in disulfides['pairs']]
        disulfide_note = disulfides['note'] + ' ' + ', '.join(pairs) + '.'
    notes = [note for note in (projection_note, disulfide_note) if note is not None]
    if unobserved is not None or notes:
        provenance["warnings"] = receptor_warnings + notes
    reports,molecules,failures=[],[],[]
    try:
        native=validate_vina_output(data["poses"],data["ligand_pdbqt"],expected_job)
        if record.get("qc")!=native or record.get("output_qc_pass") is not native["ok"]:
            raise ResultDeliveryError("RESULT_INPUT_INVALID","Retained native QC differs from current raw-pose/job checks",stage="inputs")
        ligand=authoritative(data["ligand_authoritative"])
        mapped,merged,parsed=validate_mapping(ligand,_loads(data["atom_mapping"]),data["ligand_pdbqt"].decode("ascii"))
        provenance["atom_mapping"]={"source":"retained authoritative_index->pdbqt_serial; original coordinate and available Meeko remarks checked",
                                    "authoritative_to_pdbqt":[{"authoritative_index":i,"pdbqt_serial":mapped.get(i)} for i in range(len(ligand.elements))],
                                    "missing_nonpolar_h_indices":list(merged),"retained_map_sha256":refs["atom_mapping"].sha256,
                                    "meeko_remark_presence":{k:bool(v) for k,v in parsed.items()}}
        bonds=bond_reference(ligand.molecule)
        from aidd_docking.preparation.stereo import cip_metadata
        provenance["stereochemistry"]=cip_metadata()
        provenance["bond_reference"]={"sha256":refs["ligand_authoritative"].sha256,"lengths":bonds}
        receptor=parse_pdbqt(data["receptor_pdbqt"].decode("ascii"))
        reference_mol=None
        reference_identity=check("not_assessed","reference_not_supplied")
        frame=check("not_assessed","reference_not_supplied")
        if ref_data is not None:
            frame=frame_check(common_frame,companion["site"],refs["receptor_pdbqt"].sha256,reference.sha256)
            try:
                reference_mol=read_sdf(ref_data)
                auth_key,ref_key=chemical_key(ligand.molecule),chemical_key(reference_mol)
                reference_identity=check("pass" if auth_key==ref_key else "not_assessed",
                    "exact_computational_chemical_state_matches" if auth_key==ref_key else "reference_chemical_state_graph_or_stereo_differs",
                    authoritative_chemical_key=auth_key,reference_chemical_key=ref_key,
                    scope="supplied chemical records only; biological protonation/source correctness not established")
            except (ValueError,RuntimeError) as exc:
                reference_identity=check("not_assessed","reference_invalid_or_unsupported",detail=str(exc))
        provenance["rmsd_reference_identity"]=reference_identity
        provenance["common_frame"]=frame
        models=[]
        active=[]
        for line in data["poses"].decode("ascii").splitlines():
            if line.startswith("MODEL"):
                active=[]
            elif line.strip()=="ENDMDL":
                models.append("\n".join(active)+"\n")
            else:
                active.append(line)
        for rank,text in enumerate(models,1):
            check_pose_remarks(text,parsed)
            atoms=parse_pdbqt(text,ligand=True)
            pose,origins=materialize(ligand,mapped,merged,atoms)
            checks,observed=pose_qc(ligand.molecule,pose,origins,bonds,atoms,receptor,expected_job,native,rank)
            if reference_mol is None or reference_identity["status"]!="pass":
                rmsd=check("not_assessed",reference_identity["reason"],value_angstrom=None)
            else:
                rmsd=no_fit_rmsd(observed,reference_mol,frame=frame,stereo_status=checks["stereo"]["status"])
            report={"rank":rank,"vina_affinity_kcal_mol":native["poses"][rank-1]["affinity_kcal_mol"],
                    "checks":checks,"status":reduce_checks(checks),"rmsd":rmsd,"hydrogen_origins":origins}
            context=unobserved_model_context(unobserved,atoms,receptor)
            if context is not None:
                report["unobserved_receptor_context"]=context
                observed.SetProp("unobserved_receptor_context",json.dumps(context,allow_nan=False))
            for name,value in checks.items():
                if value["status"]=="fail":
                    failures.append({"code":"RESULT_QC_FAILED","stage":name,"rank":rank,"reason":value["reason"]})
            observed.SetProp("rank",str(rank))
            observed.SetProp("vina_affinity_kcal_mol",str(report["vina_affinity_kcal_mol"]))
            observed.SetProp("authoritative_sha256",refs["ligand_authoritative"].sha256)
            observed.SetProp("authoritative_to_pdbqt",json.dumps(provenance["atom_mapping"]["authoritative_to_pdbqt"],allow_nan=False))
            observed.SetProp("hydrogen_origins",json.dumps(origins,allow_nan=False))
            observed.SetProp("result_qc",json.dumps(checks,allow_nan=False))
            observed.SetProp("reference_rmsd",json.dumps(rmsd,allow_nan=False))
            molecules.append(observed)
            reports.append(report)
        summaries={name:{status:sum(p["checks"][name]["status"]==status for p in reports) for status in ("pass","fail","not_assessed")} for name in CHECKS}
        summaries["rmsd"]={status:sum(p["rmsd"]["status"]==status for p in reports) for status in ("pass","fail","not_assessed")}
        status="completed_with_qc_failures" if failures else "completed_with_unassessed_checks" if any(v["not_assessed"] for v in summaries.values()) else "completed"
        qc={"schema_id":"aidd-result-qc-v1","delivery_status":status,"pose_count":len(reports),"poses":reports,"summary":summaries,
            "all_input_poses_retained":len(reports)==native["pose_count"],"scope":provenance["claim_boundary"]}
        files={"poses.pdbqt":data["poses"],"poses.sdf":_sdf(molecules),"scores.csv":_scores(reports),
               "qc.json":_json(qc),"failures.json":_json(failures),"README.md":_readme(pair.case_id,pair.job_id,status,len(reports),limitations,receptor_warnings=receptor_warnings,projection_note=projection_note,disulfide_note=disulfide_note)}
        if files["poses.sdf"].count(b"$$$$")!=native["pose_count"]:
            raise ResultDeliveryError("RESULT_SERIALIZATION_FAILED","SDF count differs from raw pose count",stage="writing")
        _recheck(snapshots)
        provenance.update(delivery_status=status,pose_count=len(reports))
        _publish(destination,files,provenance)
        return ResultBundle(destination,provenance,qc,tuple(failures))
    except (PreparationError,ResultDeliveryError,ValueError,RuntimeError,OSError,KeyError,TypeError) as exc:
        if isinstance(exc,ResultDeliveryError) and exc.stage=="writing":
            raise
        if isinstance(exc,ResultDeliveryError) and exc.code=="RESULT_INPUT_CHANGED":
            exc.evidence.update(delivery_status="failed",inputs=provenance["inputs"],output_created=False)
            raise
        code=exc.code if isinstance(exc,ResultDeliveryError) else "RESULT_PARSE_FAILED" if isinstance(exc,PreparationError) else "RESULT_DELIVERY_FAILED"
        stage=exc.stage if isinstance(exc,ResultDeliveryError) else "parsing" if isinstance(exc,PreparationError) else "materialization"
        failure={"code":code,"stage":stage,"message":str(exc)}
        evidence={"delivery_status":"failed","directory":str(destination),"fatal_failure":failure,
                  "processed_pose_count":len(reports),"raw_pdbqt_retained":True,"all_input_poses_materialized_as_sdf":False}
        provenance["delivery_status"]="failed"
        provenance["fatal_failure"]=failure
        # Preserve verified raw bytes and failure provenance, never fabricate a SDF.
        _recheck(snapshots)
        _publish(destination,{"poses.pdbqt":data["poses"],"qc.json":_json(evidence),
                             "failures.json":_json([*failures,failure]),
                             "README.md":_readme(pair.case_id,pair.job_id,"failed",len(reports),limitations,failure=str(exc),receptor_warnings=receptor_warnings,projection_note=projection_note,disulfide_note=disulfide_note)},provenance)
        raise ResultDeliveryError(code,str(exc),stage=stage,evidence=evidence) from exc
