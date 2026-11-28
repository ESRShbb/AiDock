"""engines.rigid.compat: the shim 2A contract translation layer (OSS-RIGID-2 R3).

兼容方向声明（shim 2A contract；planner §14.4）：
唯一执行逻辑在 package；旧入口翻译是 2A 契约。
2B（就地改 ``run_project_workflow.py`` / ``run_batch_jobs.py`` /
``ifd_engine.rigid_engine``）**未授权**（unauthorized）；本模块是包内翻译层，
不是公开产品 wire，也不是执行路径。
兼容期：至 OSS-RIGID-4 前由用户另裁；本阶段不设 sunset 假日期。

Inbound (旧 → 包): a project-relative layout row — exactly the ``BackendJob``
wire keys plus ``mode``, all values strings — → ``DockingRequest`` +
``BackendJob``. Legacy 14/20-column manifest normalization stays in the
legacy chain: round 3 migrates no preparation, so the legacy preparation
columns (``pdb_id`` / ``protein_file`` / ``ligand_file`` / ``ligand_smiles``
/ …) have no package target and are deliberately untranslated. Unknown or
missing columns and a wrong column count fail closed.

Outbound (包 → 旧): an ``ExecutionResult`` → the legacy 30-column summary
mapping, the canonical 4-column warning rows, and the 7-column failed row.
Field names and order are copied verbatim from the legacy runner's
``SUMMARY_FIELDS`` / ``WARNING_FIELDS`` / ``FAILED_FIELDS`` (read-only
authority; the legacy modules are never imported here).

fail-closed rules (planner §14.4):

- unknown/missing column, unknown ``mode`` (strictly ``docking`` |
  ``redocking``, case-sensitive), non-string or unparseable values →
  ``ValueError``;
- absolute paths, drive letters, backslashes and ``..`` are rejected by the
  ``BackendJob`` relative-posix path rule;
- path columns fill relative paths only (or the empty string when the
  round-2 wire does not carry the value — see the column deltas below);
- ``config_sha256`` comes only from the provenance/config ``ArtifactRef``
  digest — never hardcoded;
- ``engine_binary`` is always the empty string; no executable path
  (``vina`` / ``bash`` / …) ever enters the wire;
- status mapping is literal: ``blocked`` → ``blocked``, ``completed`` →
  ``completed``, ``completed_with_warnings`` → ``completed_with_warnings``,
  ``failed`` → ``failed``. A blocked result is NEVER translated as
  ``completed``;
- unknown ``ExecutionResult`` extensions are ignored, never folded into
  the summary.

Column deltas (round-2 wire deliberately excludes raw spawn text; documented
in ``docs/oss_rigid_api_decision_record.md`` §6.7): ``log_path`` /
``return_code`` / ``last_command`` / ``stdout_tail`` / ``stderr_tail`` /
``rmsd_report_path`` stay empty (the wire binds argv by ``argv_sha256`` and
carries no spawn tails); ``rmsd_status`` copies the legacy ``base_summary``
values verbatim (docking → ``not_applicable``, redocking → ``not_run`` —
RMSD is not computed in round 3); ``ligand_preparation_*`` copies the legacy
not-requested state verbatim (``false`` / ``not_requested`` / ``""`` /
``""``); ``dry_run`` is ``false`` because compat outbound translates
execute-stage results only — the execute stage is never a dry-run.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Mapping

from aidd_docking.backends.contracts import BackendJob
from aidd_docking.core.contracts import (
    DockingRequest,
    EngineId,
    ExecutionResult,
    ResultStatus,
)
from aidd_docking.engines.rigid.result import ARTIFACT_KIND_POSES

SUMMARY_FIELDS: tuple[str, ...] = (
    "job_id",
    "mode",
    "status",
    "ligand_preparation_requested",
    "ligand_preparation_status",
    "ligand_preparation_return_code",
    "ligand_preparation_message",
    "config_path",
    "log_path",
    "out_pdbqt_path",
    "result_report_path",
    "rmsd_report_path",
    "receptor_pdbqt",
    "ligand_pdbqt",
    "dry_run",
    "return_code",
    "rmsd_return_code",
    "rmsd_status",
    "failed_reason",
    "warning_count",
    "last_command",
    "stdout_tail",
    "stderr_tail",
    "engine_name",
    "engine_version",
    "engine_binary",
    "engine_status",
    "seed",
    "seed_source",
    "config_sha256",
)

WARNING_FIELDS: tuple[str, ...] = (
    "job_id",
    "warning_type",
    "warning_message",
    "warning_code",
)

FAILED_FIELDS: tuple[str, ...] = (
    "job_id",
    "failure_stage",
    "failure_reason",
    "command",
    "return_code",
    "stdout_tail",
    "stderr_tail",
)

INBOUND_MODES: tuple[str, ...] = ("docking", "redocking")
INBOUND_FIELDS: tuple[str, ...] = tuple(BackendJob.__dataclass_fields__) + ("mode",)

# Literal legacy status view (planner §14.4); ResultStatus members equal the
# legacy strings today — the table pins the mapping instead of relying on it.
_LEGACY_STATUS: dict[str, str] = {
    ResultStatus.BLOCKED.value: "blocked",
    ResultStatus.COMPLETED.value: "completed",
    ResultStatus.COMPLETED_WITH_WARNINGS.value: "completed_with_warnings",
    ResultStatus.FAILED.value: "failed",
}

# Legacy ``base_summary`` verbatim values for the not-requested preparation
# state (round 3 migrates no preparation).
_LIGAND_PREP_NOT_REQUESTED: dict[str, str] = {
    "ligand_preparation_requested": "false",
    "ligand_preparation_status": "not_requested",
    "ligand_preparation_return_code": "",
    "ligand_preparation_message": "",
}


@dataclass(frozen=True)
class ManifestInbound:
    """2A inbound translation result: layout row → package wire + mode."""

    request: DockingRequest
    job: BackendJob
    mode: str

    def __post_init__(self) -> None:
        if not isinstance(self.request, DockingRequest):
            raise ValueError("inbound.request must be a core DockingRequest")
        if not isinstance(self.job, BackendJob):
            raise ValueError("inbound.job must be a BackendJob")
        if self.mode not in INBOUND_MODES:
            raise ValueError(
                f"inbound.mode must be one of: {', '.join(INBOUND_MODES)}"
            )

    def to_dict(self) -> dict[str, Any]:
        return {
            "request": self.request.to_dict(),
            "job": self.job.to_dict(),
            "mode": self.mode,
        }


def translate_inbound_manifest_row(
    row: Mapping[str, Any],
    *,
    project_id: str | None = None,
) -> ManifestInbound:
    """Legacy layout row → ``DockingRequest`` + ``BackendJob`` (fail-closed)."""
    values = _require_layout_row(row)
    mode = _require_mode(values["mode"])
    job_id = _require_nonempty(values["job_id"], "layout row job_id")
    geometry = {
        name: _require_nonempty(
            values[name], f"layout row {name}"
        )
        for name in ("receptor_pdbqt", "ligand_pdbqt", "output_dir")
    }
    coordinates = {
        name: _require_nonempty(
            values[name], f"layout row {name}"
        )
        for name in ("center_x", "center_y", "center_z", "box_x", "box_y", "box_z")
    }
    counts = {
        name: _require_int_string(values[name], f"layout row {name}")
        for name in ("exhaustiveness", "num_modes", "cpu")
    }
    seed = _require_optional_seed(values["seed"])
    seed_source = _require_nonempty(values["seed_source"], "layout row seed_source")
    seed_policy = _require_nonempty(values["seed_policy"], "layout row seed_policy")
    job = BackendJob(
        job_id=job_id,
        receptor_pdbqt=geometry["receptor_pdbqt"],
        ligand_pdbqt=geometry["ligand_pdbqt"],
        center_x=coordinates["center_x"],
        center_y=coordinates["center_y"],
        center_z=coordinates["center_z"],
        box_x=coordinates["box_x"],
        box_y=coordinates["box_y"],
        box_z=coordinates["box_z"],
        output_dir=geometry["output_dir"],
        exhaustiveness=counts["exhaustiveness"],
        num_modes=counts["num_modes"],
        cpu=counts["cpu"],
        seed=seed,
        seed_source=seed_source,
        seed_policy=seed_policy,
    )
    request = DockingRequest(
        case_id=job_id,
        job_id=job_id,
        requested_engine=EngineId.RIGID,
        project_id=project_id,
    )
    return ManifestInbound(request=request, job=job, mode=mode)


def translate_outbound_result(result: ExecutionResult) -> dict[str, str]:
    """``ExecutionResult`` → legacy 30-column summary view (relative paths only).

    The legacy view is a translation, not the product wire: ``status`` maps
    literally (a blocked result stays ``blocked``, never ``completed``),
    ``config_sha256`` only carries the real provenance digest, and columns
    the round-2 wire does not bind (spawn tails, log path, raw command)
    stay empty.
    """
    if not isinstance(result, ExecutionResult):
        raise ValueError("outbound summary requires a core ExecutionResult")
    provenance = result.provenance
    poses_path = ""
    report_path = ""
    for artifact in result.artifacts:
        if artifact.kind == ARTIFACT_KIND_POSES:
            if not poses_path:
                poses_path = artifact.relative_path
        elif not report_path:
            report_path = artifact.relative_path
    failure = result.failures[0] if result.failures else None
    mode = provenance.mode if provenance is not None else ""
    status = _LEGACY_STATUS[result.status.value]
    row: dict[str, str] = {
        "job_id": result.job_id,
        "mode": mode,
        "status": status,
        "ligand_preparation_requested": _LIGAND_PREP_NOT_REQUESTED[
            "ligand_preparation_requested"
        ],
        "ligand_preparation_status": _LIGAND_PREP_NOT_REQUESTED[
            "ligand_preparation_status"
        ],
        "ligand_preparation_return_code": _LIGAND_PREP_NOT_REQUESTED[
            "ligand_preparation_return_code"
        ],
        "ligand_preparation_message": _LIGAND_PREP_NOT_REQUESTED[
            "ligand_preparation_message"
        ],
        "config_path": (
            provenance.config.relative_path if provenance is not None else ""
        ),
        "log_path": "",
        "out_pdbqt_path": poses_path,
        "result_report_path": report_path,
        "rmsd_report_path": "",
        "receptor_pdbqt": (
            provenance.receptor.relative_path if provenance is not None else ""
        ),
        "ligand_pdbqt": (
            provenance.ligand.relative_path if provenance is not None else ""
        ),
        "dry_run": "false",
        "return_code": "",
        "rmsd_return_code": "",
        "rmsd_status": _rmsd_status(mode),
        "failed_reason": failure.message if failure is not None else "",
        "warning_count": str(len(result.warnings)),
        "last_command": "",
        "stdout_tail": "",
        "stderr_tail": "",
        "engine_name": (
            provenance.backend_id if provenance is not None else ""
        ),
        "engine_version": (
            provenance.backend_version if provenance is not None else ""
        ),
        "engine_binary": "",
        "engine_status": "configured" if (
            provenance is not None and provenance.backend_id
        ) else "",
        "seed": "" if provenance is None else str(provenance.seed),
        "seed_source": provenance.seed_source if provenance is not None else "",
        "config_sha256": provenance.config.sha256 if provenance is not None else "",
    }
    if tuple(row) != SUMMARY_FIELDS:  # pragma: no cover - structural pin
        raise AssertionError("summary row key order drifted from SUMMARY_FIELDS")
    return row


def translate_outbound_warning_rows(result: ExecutionResult) -> list[dict[str, str]]:
    """``ExecutionResult`` → canonical 4-column legacy warning rows.

    ``warning_type`` and ``warning_code`` both carry the package failure
    code (the legacy rule ``warning_code or warning_type`` defaults the
    code to the type; a ``WarningRecord.code`` is always non-empty).
    """
    if not isinstance(result, ExecutionResult):
        raise ValueError("outbound warning rows require a core ExecutionResult")
    return [
        {
            "job_id": result.job_id,
            "warning_type": warning.code,
            "warning_message": warning.message,
            "warning_code": warning.code,
        }
        for warning in result.warnings
    ]


def translate_outbound_failed_row(result: ExecutionResult) -> dict[str, str]:
    """``ExecutionResult`` → legacy 7-column failed row (status=failed only).

    ``failure_stage`` projects the package failure contract code (the
    closest machine-readable token; the wire carries no legacy stage),
    ``failure_reason`` the failure message. ``command`` /
    ``return_code`` / ``stdout_tail`` / ``stderr_tail`` stay empty (not on
    the round-2 wire). Any other status → ``ValueError``: a completed or
    blocked result is never shaped like a failed row.
    """
    if not isinstance(result, ExecutionResult):
        raise ValueError("outbound failed row requires a core ExecutionResult")
    if result.status is not ResultStatus.FAILED:
        raise ValueError(
            f"outbound failed row requires status=failed; got {result.status.value!r}"
        )
    failure = result.failures[0]
    row = {
        "job_id": result.job_id,
        "failure_stage": failure.code,
        "failure_reason": failure.message,
        "command": "",
        "return_code": "",
        "stdout_tail": "",
        "stderr_tail": "",
    }
    if tuple(row) != FAILED_FIELDS:  # pragma: no cover - structural pin
        raise AssertionError("failed row key order drifted from FAILED_FIELDS")
    return row


def _rmsd_status(mode: str) -> str:
    """Legacy ``base_summary`` verbatim for the round-3 RMSD placeholder."""
    if mode == "docking":
        return "not_applicable"
    if mode == "redocking":
        return "not_run"
    return ""


def _require_layout_row(row: object) -> Mapping[str, Any]:
    """Exact-fields + string-values check for one project-relative layout row."""
    if not isinstance(row, Mapping):
        raise ValueError("layout row must be an object")
    unknown = sorted(str(key) for key in row if key not in INBOUND_FIELDS)
    missing = sorted(str(field) for field in INBOUND_FIELDS if field not in row)
    if unknown:
        raise ValueError(f"layout row has unknown columns: {', '.join(unknown)}")
    if missing:
        raise ValueError(f"layout row has missing columns: {', '.join(missing)}")
    for name in INBOUND_FIELDS:
        if not isinstance(row[name], str):
            raise ValueError(f"layout row {name} must be a string value")
    return row


def _require_mode(value: str) -> str:
    if value not in INBOUND_MODES:
        raise ValueError(
            f"layout row mode must be one of: {', '.join(INBOUND_MODES)}"
        )
    return value


def _require_nonempty(value: str, field_name: str) -> str:
    if not value.strip():
        raise ValueError(f"{field_name} must be a non-empty string")
    return value


def _require_int_string(value: str, field_name: str) -> int:
    text = _require_nonempty(value, field_name)
    try:
        number = int(text)
    except ValueError as exc:
        raise ValueError(f"{field_name} must be an integer string") from exc
    if number < 1:
        raise ValueError(f"{field_name} must be an integer >= 1")
    return number


def _require_optional_seed(value: str) -> int | None:
    """Empty seed stays wire-``None``; the frozen gate blocks it at validate."""
    if not value.strip():
        return None
    try:
        number = int(value)
    except ValueError as exc:
        raise ValueError("layout row seed must be an integer string") from exc
    if number < 1:
        raise ValueError("layout row seed must be an integer >= 1")
    return number


__all__ = [
    "FAILED_FIELDS",
    "INBOUND_FIELDS",
    "INBOUND_MODES",
    "SUMMARY_FIELDS",
    "WARNING_FIELDS",
    "ManifestInbound",
    "translate_inbound_manifest_row",
    "translate_outbound_failed_row",
    "translate_outbound_result",
    "translate_outbound_warning_rows",
]
