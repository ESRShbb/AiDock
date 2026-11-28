"""BackendResult / SpawnOutcome → ExecutionResult normalization (OSS-RIGID-2).

Maps the bounded-spawn and backend-parse outcomes onto the product wire:

- spawn violation (timeout / stdout cap / stderr cap) → ``FAILED`` with
  failure code ``TIMEOUT`` / ``STDOUT_CAP`` / ``STDERR_CAP``; parse is
  skipped in that case, outputs stay empty, provenance is carried;
- backend parse failure → ``FAILED`` with ``PARSE_FAILED`` (a failed parse
  is never shaped like a success and never yields a zero-pose completed);
- ``parsed`` → ``COMPLETED`` with digest-bound artifacts (docked poses +
  report), pose count, and affinity scores read from the real report file;
- ``parsed_with_warnings`` → ``COMPLETED_WITH_WARNINGS`` (partial success is
  never ``completed``).

Provenance digests are computed from real bytes: config from the backend
command artifact, receptor/ligand from the input files, argv from the UTF-8
JSON array of the flags-only argv tuple.
"""

from __future__ import annotations

import csv
import hashlib
import io
import json
import math
from pathlib import Path
from typing import Any

from aidd_docking.backends.base import DockingBackend
from aidd_docking.backends.contracts import (
    PARSE_STATUS_FAILED,
    PARSE_STATUS_PARSED,
    PARSE_STATUS_PARSED_WITH_WARNINGS,
    BackendCommand,
    BackendJob,
    BackendResult,
)
from aidd_docking.backends.vina import RESULT_REPORT_FIELDS, resolve_seed
from aidd_docking.core.artifacts import ArtifactRef
from aidd_docking.core.contracts import (
    DockingRequest,
    EngineId,
    ExecutionProvenance,
    ExecutionResult,
    FailureRecord,
    ResultStatus,
    ScoreRecord,
    WarningRecord,
)
from aidd_docking.core.errors import StrictContractError
from aidd_docking.core.process import (
    VIOLATION_STDERR_CAP,
    VIOLATION_STDOUT_CAP,
    VIOLATION_TIMEOUT,
    SpawnOutcome,
)
from aidd_docking.engines.rigid.descriptor import (
    RIGID_DESCRIPTOR_API_VERSION,
    RIGID_ENGINE_ID,
)

FAILURE_CODE_TIMEOUT = "TIMEOUT"
FAILURE_CODE_STDOUT_CAP = "STDOUT_CAP"
FAILURE_CODE_STDERR_CAP = "STDERR_CAP"
FAILURE_CODE_PARSE_FAILED = "PARSE_FAILED"
WARNING_CODE_BACKEND_PARSE = "BACKEND_PARSE_WARNING"

SCORE_NAME_AFFINITY = "affinity_kcal_mol"
SCORE_UNIT_KCAL_MOL = "kcal/mol"
PROVENANCE_MODE_DOCKING = "docking"
ARTIFACT_KIND_POSES = "docking_poses"
ARTIFACT_KIND_RECEPTOR = "receptor_input"
ARTIFACT_KIND_LIGAND = "ligand_input"
ARTIFACT_MEDIA_TYPE_PDBQT = "chemical/x-pdbqt"

_VIOLATION_FAILURE_CODES = {
    VIOLATION_TIMEOUT: FAILURE_CODE_TIMEOUT,
    VIOLATION_STDOUT_CAP: FAILURE_CODE_STDOUT_CAP,
    VIOLATION_STDERR_CAP: FAILURE_CODE_STDERR_CAP,
}


def argv_digest(argv: Any) -> str:
    """sha256 over the UTF-8 JSON array of the flags-only argv tuple."""
    payload = json.dumps(list(argv)).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def _root(base: str | Path | None) -> Path:
    return Path(base) if base is not None else Path.cwd()


def _read_bytes(path: Path) -> bytes | None:
    try:
        return path.read_bytes()
    except OSError:
        return None


def _digest_file(
    root: Path, rel_path: str, kind: str, media_type: str
) -> ArtifactRef:
    payload = _read_bytes(root / rel_path)
    if payload is None:
        raise StrictContractError(
            f"could not read file for provenance digest: {rel_path}"
        )
    return ArtifactRef(
        kind=kind,
        relative_path=rel_path,
        sha256=hashlib.sha256(payload).hexdigest(),
        size_bytes=len(payload),
        media_type=media_type,
        producer="rigid_runner",
    )


def load_scores_from_report(
    report: ArtifactRef, *, root: str | Path | None = None
) -> tuple[ScoreRecord, ...]:
    """Read affinity scores from the real report file (legacy column order)."""
    base = _root(root)
    payload = _read_bytes(base / report.relative_path)
    if payload is None:
        raise StrictContractError(
            f"could not read report for scores: {report.relative_path}"
        )
    rows = list(csv.reader(io.StringIO(payload.decode("utf-8", errors="replace"))))
    if not rows or tuple(rows[0]) != RESULT_REPORT_FIELDS:
        raise StrictContractError(
            "report header does not match the legacy RESULT_REPORT_FIELDS order"
        )
    index = {name: position for position, name in enumerate(RESULT_REPORT_FIELDS)}
    parse_col = index["parse_status"]
    affinity_col = index["affinity_kcal_mol"]
    scores: list[ScoreRecord] = []
    for row in rows[1:]:
        if len(row) <= affinity_col:
            continue
        if row[parse_col] not in (PARSE_STATUS_PARSED, PARSE_STATUS_PARSED_WITH_WARNINGS):
            continue
        text = row[affinity_col].strip()
        if not text:
            continue
        try:
            value = float(text)
        except ValueError as exc:
            raise StrictContractError(
                f"malformed affinity in report: {text!r}"
            ) from exc
        if not math.isfinite(value):
            raise StrictContractError(f"non-finite affinity in report: {text!r}")
        scores.append(
            ScoreRecord(name=SCORE_NAME_AFFINITY, value=value, unit=SCORE_UNIT_KCAL_MOL)
        )
    return tuple(scores)


def build_provenance(
    *,
    job: BackendJob,
    command: BackendCommand,
    backend: DockingBackend,
    root: str | Path | None = None,
    mode: str = PROVENANCE_MODE_DOCKING,
    backend_binary_sha256: str | None = None,
) -> ExecutionProvenance:
    """Digest-bound provenance from real files and the flags-only argv."""
    base = _root(root)
    seed, seed_source = resolve_seed(job)
    return ExecutionProvenance(
        engine_id=RIGID_ENGINE_ID,
        engine_api_version=RIGID_DESCRIPTOR_API_VERSION,
        backend_id=str(getattr(backend, "backend_id", "")),
        backend_version=str(backend.version()),
        seed=seed,
        seed_source=seed_source,
        seed_policy=job.seed_policy,
        mode=mode,
        argv_sha256=argv_digest(command.argv),
        config=command.config,
        receptor=_digest_file(
            base, job.receptor_pdbqt, ARTIFACT_KIND_RECEPTOR, ARTIFACT_MEDIA_TYPE_PDBQT
        ),
        ligand=_digest_file(
            base, job.ligand_pdbqt, ARTIFACT_KIND_LIGAND, ARTIFACT_MEDIA_TYPE_PDBQT
        ),
        backend_binary_sha256=backend_binary_sha256,
    )


def normalize_rigid_execution(
    *,
    request: DockingRequest,
    job: BackendJob,
    command: BackendCommand,
    outcome: SpawnOutcome,
    backend_result: BackendResult | None,
    backend: DockingBackend,
    root: str | Path | None = None,
    mode: str = PROVENANCE_MODE_DOCKING,
    backend_binary_sha256: str | None = None,
) -> ExecutionResult:
    """Normalize one bounded-spawn pipeline run into the product wire."""
    provenance = build_provenance(
        job=job,
        command=command,
        backend=backend,
        root=root,
        mode=mode,
        backend_binary_sha256=backend_binary_sha256,
    )
    if outcome.violation is not None:
        code = _VIOLATION_FAILURE_CODES.get(outcome.violation, FAILURE_CODE_PARSE_FAILED)
        return ExecutionResult(
            case_id=request.case_id,
            job_id=request.job_id,
            requested_engine=EngineId.RIGID,
            selected_engine=EngineId.RIGID,
            status=ResultStatus.FAILED,
            artifacts=(),
            pose_count=0,
            warnings=(),
            failures=(
                FailureRecord(
                    code=code,
                    message=f"bounded spawn violation: {outcome.violation}",
                ),
            ),
            provenance=provenance,
        )
    if backend_result is None or backend_result.parse_status == PARSE_STATUS_FAILED:
        detail = (
            "; ".join(backend_result.warnings)
            if backend_result is not None
            else "backend produced no parseable result"
        )
        return ExecutionResult(
            case_id=request.case_id,
            job_id=request.job_id,
            requested_engine=EngineId.RIGID,
            selected_engine=EngineId.RIGID,
            status=ResultStatus.FAILED,
            artifacts=(),
            pose_count=0,
            scores=(),
            failures=(
                FailureRecord(
                    code=FAILURE_CODE_PARSE_FAILED,
                    message=detail or "backend parse failed",
                ),
            ),
            provenance=provenance,
        )
    scores = load_scores_from_report(backend_result.report, root=root)
    base = _root(root)
    poses_artifact = _digest_file(
        base, command.out_pdbqt_path, ARTIFACT_KIND_POSES, ARTIFACT_MEDIA_TYPE_PDBQT
    )
    artifacts = (poses_artifact, backend_result.report)
    warnings = tuple(
        WarningRecord(code=WARNING_CODE_BACKEND_PARSE, message=message)
        for message in backend_result.warnings
    )
    if backend_result.parse_status == PARSE_STATUS_PARSED_WITH_WARNINGS:
        status = ResultStatus.COMPLETED_WITH_WARNINGS
    else:
        status = ResultStatus.COMPLETED
    return ExecutionResult(
        case_id=request.case_id,
        job_id=request.job_id,
        requested_engine=EngineId.RIGID,
        selected_engine=EngineId.RIGID,
        status=status,
        artifacts=artifacts,
        pose_count=backend_result.pose_count,
        warnings=warnings,
        failures=(),
        scores=scores,
        provenance=provenance,
    )


__all__ = [
    "ARTIFACT_KIND_POSES",
    "FAILURE_CODE_PARSE_FAILED",
    "FAILURE_CODE_STDERR_CAP",
    "FAILURE_CODE_STDOUT_CAP",
    "FAILURE_CODE_TIMEOUT",
    "PROVENANCE_MODE_DOCKING",
    "SCORE_NAME_AFFINITY",
    "SCORE_UNIT_KCAL_MOL",
    "WARNING_CODE_BACKEND_PARSE",
    "argv_digest",
    "build_provenance",
    "load_scores_from_report",
    "normalize_rigid_execution",
]
