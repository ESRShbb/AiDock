"""Strict wire-contract tests for aidd_docking.core.contracts (BUILDER round 1).

Covers: required-field rejection, unknown top-level-field rejection, schema
id pinning, ``auto`` exclusion from DockingRequest (P1-03 §4.2), portable job
identity rules, and plan/dry-run/execute result shape invariants. All checks
are pure in-memory; ArtifactRef rejection details are covered by
tests/oss_rigid/test_path_and_digest_reject.py (AUDITOR-owned).
"""

from __future__ import annotations

from typing import Any

import pytest

from aidd_docking.core.artifacts import ArtifactRef
from aidd_docking.core.contracts import (
    SCHEMA_VERSION,
    DockingRequest,
    DryRunResult,
    EngineId,
    ExecutionResult,
    FailureRecord,
    PlanResult,
    PlanStatus,
    ResultStatus,
    WarningRecord,
)


def _request_dict(**overrides: Any) -> dict[str, Any]:
    data: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "case_id": "case-1",
        "job_id": "job-1",
        "requested_engine": "rigid",
        "project_id": None,
        "manifest_path": None,
    }
    data.update(overrides)
    return data


def _artifact() -> ArtifactRef:
    return ArtifactRef(
        kind="docking_poses",
        relative_path="poses/docked.sdf",
        sha256="e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
        size_bytes=1024,
        media_type="chemical/x-mdl-sdfile",
        producer="rigid_descriptor",
        schema_id=SCHEMA_VERSION,
    )


# ---------------------------------------------------------------- DockingRequest


def test_docking_request_round_trip() -> None:
    request = DockingRequest.from_dict(_request_dict())
    assert request.requested_engine is EngineId.RIGID
    assert DockingRequest.from_dict(request.to_dict()) == request


def test_docking_request_accepts_plain_string_engine() -> None:
    request = DockingRequest(case_id="c", job_id="j", requested_engine="local_ifd")
    assert request.requested_engine is EngineId.LOCAL_IFD


def test_docking_request_missing_required_field_rejected() -> None:
    for key in ("schema_version", "case_id", "job_id", "requested_engine"):
        data = _request_dict()
        data.pop(key)
        with pytest.raises(ValueError):
            DockingRequest.from_dict(data)


def test_docking_request_unknown_top_level_field_rejected() -> None:
    with pytest.raises(ValueError):
        DockingRequest.from_dict(_request_dict(allow_execute=True))


def test_docking_request_rejects_legacy_schema_ids() -> None:
    for bad in ("te1-lite-v1", "te2-lite-v1", "aidd.docking.contract.v1"):
        with pytest.raises(ValueError):
            DockingRequest.from_dict(_request_dict(schema_version=bad))


def test_docking_request_rejects_auto_selector() -> None:
    """P1-03 §4.2: ``auto`` lives only in RouteRequest, never in DockingRequest."""
    with pytest.raises(ValueError):
        DockingRequest.from_dict(_request_dict(requested_engine="auto"))


def test_docking_request_rejects_unknown_engine_value() -> None:
    with pytest.raises(ValueError):
        DockingRequest.from_dict(_request_dict(requested_engine="quickvina2"))


def test_docking_request_rejects_empty_identity() -> None:
    with pytest.raises(ValueError):
        DockingRequest.from_dict(_request_dict(job_id="   "))
    with pytest.raises(ValueError):
        DockingRequest.from_dict(_request_dict(case_id=""))


def test_docking_request_rejects_empty_project_id() -> None:
    with pytest.raises(ValueError):
        DockingRequest.from_dict(_request_dict(project_id=""))


@pytest.mark.parametrize(
    "bad_path",
    ["/etc/passwd", "C:\\runs\\job.sdf", "C:/runs/job.sdf", "..", "a/../b", "a\\b", ""],
)
def test_docking_request_rejects_bad_manifest_path(bad_path: str) -> None:
    with pytest.raises(ValueError):
        DockingRequest.from_dict(_request_dict(manifest_path=bad_path))


def test_docking_request_accepts_relative_manifest_path() -> None:
    request = DockingRequest.from_dict(_request_dict(manifest_path="runs/job-1.sdf"))
    assert request.manifest_path == "runs/job-1.sdf"


# ------------------------------------------------------------------- PlanResult


def _plan_dict(**overrides: Any) -> dict[str, Any]:
    data: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "case_id": "case-1",
        "job_id": "job-1",
        "requested_engine": "rigid",
        "operation": "plan",
        "status": "ready",
        "execution_allowed": True,
        "expected_artifacts": [_artifact().to_dict()],
        "warnings": [],
        "failures": [],
    }
    data.update(overrides)
    return data


def test_plan_result_round_trip() -> None:
    plan = PlanResult.from_dict(_plan_dict())
    assert plan.status is PlanStatus.READY
    assert PlanResult.from_dict(plan.to_dict()) == plan


def test_plan_result_blocked_requires_failures_and_forbids_execution() -> None:
    with pytest.raises(ValueError):
        PlanResult.from_dict(_plan_dict(status="blocked"))
    with pytest.raises(ValueError):
        PlanResult.from_dict(
            _plan_dict(
                status="blocked",
                execution_allowed=True,
                failures=[{"code": "NO_ENGINE", "message": "blocked"}],
            )
        )


def test_plan_result_ready_forbids_failures() -> None:
    with pytest.raises(ValueError):
        PlanResult.from_dict(
            _plan_dict(failures=[{"code": "X", "message": "boom"}])
        )


def test_plan_result_unknown_and_missing_fields_rejected() -> None:
    with pytest.raises(ValueError):
        PlanResult.from_dict(_plan_dict(extra="nope"))
    data = _plan_dict()
    data.pop("status")
    with pytest.raises(ValueError):
        PlanResult.from_dict(data)


# ----------------------------------------------------------------- DryRunResult


def _dry_run_dict(**overrides: Any) -> dict[str, Any]:
    data: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "case_id": "case-1",
        "job_id": "job-1",
        "requested_engine": "rigid",
        "operation": "dry_run",
        "status": "completed",
        "expected_artifacts": [_artifact().to_dict()],
        "warnings": [],
        "failures": [],
    }
    data.update(overrides)
    return data


def test_dry_run_result_round_trip() -> None:
    dry = DryRunResult.from_dict(_dry_run_dict())
    assert DryRunResult.from_dict(dry.to_dict()) == dry


def test_dry_run_result_status_transitions_rejected() -> None:
    with pytest.raises(ValueError):
        DryRunResult.from_dict(_dry_run_dict(status="blocked"))
    with pytest.raises(ValueError):
        DryRunResult.from_dict(
            _dry_run_dict(status="completed_with_warnings")
        )
    with pytest.raises(ValueError):
        DryRunResult.from_dict(
            _dry_run_dict(
                status="completed",
                warnings=[{"code": "W", "message": "careful"}],
            )
        )
    with pytest.raises(ValueError):
        DryRunResult.from_dict(
            _dry_run_dict(failures=[{"code": "X", "message": "boom"}])
        )


def test_dry_run_result_rejects_wrong_operation() -> None:
    with pytest.raises(ValueError):
        DryRunResult.from_dict(_dry_run_dict(operation="execute"))


# -------------------------------------------------------------- ExecutionResult


def _execution_dict(**overrides: Any) -> dict[str, Any]:
    data: dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "case_id": "case-1",
        "job_id": "job-1",
        "requested_engine": "rigid",
        "selected_engine": "rigid",
        "operation": "execute",
        "status": "completed",
        "artifacts": [_artifact().to_dict()],
        "pose_count": 3,
        "warnings": [],
        "failures": [],
    }
    data.update(overrides)
    return data


def test_execution_result_round_trip() -> None:
    result = ExecutionResult.from_dict(_execution_dict())
    assert result.selected_engine is EngineId.RIGID
    assert ExecutionResult.from_dict(result.to_dict()) == result


def test_execution_result_blocked_cannot_claim_outputs() -> None:
    with pytest.raises(ValueError):
        ExecutionResult.from_dict(_execution_dict(status="blocked"))
    with pytest.raises(ValueError):
        ExecutionResult.from_dict(
            _execution_dict(
                status="blocked",
                pose_count=2,
                failures=[{"code": "B", "message": "blocked"}],
            )
        )


def test_execution_result_completed_requires_outputs_and_selected_engine() -> None:
    with pytest.raises(ValueError):
        ExecutionResult.from_dict(_execution_dict(artifacts=[], pose_count=0))
    with pytest.raises(ValueError):
        ExecutionResult.from_dict(_execution_dict(selected_engine=None))


def test_execution_result_failed_requires_failures() -> None:
    with pytest.raises(ValueError):
        ExecutionResult.from_dict(_execution_dict(status="failed"))


def test_result_shapes_have_no_raw_path_fields() -> None:
    for cls in (PlanResult, DryRunResult, ExecutionResult):
        field_names = set(cls.__dataclass_fields__)
        assert "project_root" not in field_names
        assert "manifest_path" not in field_names


# ------------------------------------------------------- record + artifact refs


def test_warning_and_failure_records_round_trip() -> None:
    warning = WarningRecord(code="DEPRECATED_FIELD", message="ignored")
    failure = FailureRecord(code="ENGINE_MISSING", message="not installed")
    assert WarningRecord.from_dict(warning.to_dict()) == warning
    assert FailureRecord.from_dict(failure.to_dict()) == failure
    with pytest.raises(ValueError):
        WarningRecord.from_dict({"code": "ONLY_CODE"})
    with pytest.raises(ValueError):
        FailureRecord.from_dict({"code": "C", "message": "m", "extra": 1})


def test_artifact_ref_round_trip_with_optional_schema_id() -> None:
    artifact = _artifact()
    assert ArtifactRef.from_dict(artifact.to_dict()) == artifact
    minimal = ArtifactRef(
        kind="log",
        relative_path="logs/run.txt",
        sha256="e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855",
        size_bytes=10,
        media_type="text/plain",
        producer="test",
    )
    assert minimal.schema_id is None
    assert ArtifactRef.from_dict(minimal.to_dict()) == minimal


def test_schema_version_constant_is_tentative_public_id() -> None:
    assert SCHEMA_VERSION == "aidd.docking.contract.v0"
