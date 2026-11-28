"""What a review is allowed to say, and the report that carries it.

Planner rounds §10.3.2 keeps this module separate from ``review.contracts``
on purpose: bundle wire types and science language are reviewed on different
axes, so the claim boundary never becomes a bundle field.

Two boundary fields are structurally pinned to ``False``. Constructing either
as ``True`` raises, and the packaged report schema declares the same two as
``const: false``, so neither this package nor a downstream consumer of the
report can express those claims:

``experimental_binding_mode_proven``
    A docking pose is a model. Passing this review says nothing about
    measured binding geometry.
``method_validation_status_changed``
    A passing review does not move any engine's ``validated`` /
    ``recommended`` / ``method_validation_status`` field. Those stay owned by
    method validation.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from enum import Enum
from functools import lru_cache
from importlib.resources import files
from typing import Any, Mapping

from aidd_docking.core.errors import StrictContractError

REPORT_SCHEMA_VERSION = "aidd.docking.review.report.v0"

SCHEMA_PACKAGE = "aidd_docking.review.schemas"
REPORT_SCHEMA_RESOURCE = "review_report.v0.json"

#: Boundary fields that may never be constructed as ``True``.
PINNED_FALSE_CLAIM_FIELDS: tuple[str, ...] = (
    "experimental_binding_mode_proven",
    "method_validation_status_changed",
)


class ReviewVerdict(str, Enum):
    """Minimal verdict set for this stage. No SAR / triage / closure tiers."""

    PASS = "PASS"
    INCONCLUSIVE = "INCONCLUSIVE"
    FAIL = "FAIL"


class ReviewStageStatus(str, Enum):
    """Per-stage outcome. ``NOT_ASSESSED`` is never an implicit pass."""

    PASS = "PASS"
    FAIL = "FAIL"
    NOT_ASSESSED = "NOT_ASSESSED"


def _require_bool(value: object, field_name: str) -> bool:
    if not isinstance(value, bool):
        raise StrictContractError(f"{field_name} must be a bool")
    return value


def _require_nonempty_string(value: object, field_name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise StrictContractError(f"{field_name} must be a non-empty string")
    return value


def _require_mapping(data: object, label: str) -> Mapping[str, Any]:
    if not isinstance(data, Mapping):
        raise StrictContractError(f"{label} must be an object")
    return data


def _require_string_tuple(value: object, field_name: str) -> tuple[str, ...]:
    if isinstance(value, str) or not isinstance(value, (list, tuple)):
        raise StrictContractError(f"{field_name} must be an array of strings")
    return tuple(_require_nonempty_string(item, f"{field_name}[]") for item in value)


def _require_enum_member(value: object, enum_cls: type, field_name: str) -> Any:
    try:
        return enum_cls(value)
    except ValueError as exc:
        allowed = ", ".join(member.value for member in enum_cls)
        raise StrictContractError(
            f"{field_name} must be one of: {allowed}"
        ) from exc


@dataclass(frozen=True)
class ClaimBoundary:
    """The explicit limits attached to every review report.

    Field order follows the planner definition. ``snapshot_review_only`` and
    ``ensemble_persistence_not_inferred`` default to the conservative value,
    so an omitted field restricts the claim rather than widening it.
    """

    pose_suitable_for_medchem_interpretation: bool
    experimental_binding_mode_proven: bool = False
    method_validation_status_changed: bool = False
    snapshot_review_only: bool = True
    ensemble_persistence_not_inferred: bool = True

    def __post_init__(self) -> None:
        _require_bool(
            self.pose_suitable_for_medchem_interpretation,
            "claim_boundary.pose_suitable_for_medchem_interpretation",
        )
        _require_bool(self.snapshot_review_only, "claim_boundary.snapshot_review_only")
        _require_bool(
            self.ensemble_persistence_not_inferred,
            "claim_boundary.ensemble_persistence_not_inferred",
        )
        for name in PINNED_FALSE_CLAIM_FIELDS:
            value = getattr(self, name)
            _require_bool(value, f"claim_boundary.{name}")
            if value is not False:
                raise StrictContractError(
                    f"claim_boundary.{name} is structurally false and cannot be set true"
                )

    def to_dict(self) -> dict[str, bool]:
        return {
            "pose_suitable_for_medchem_interpretation": (
                self.pose_suitable_for_medchem_interpretation
            ),
            "experimental_binding_mode_proven": self.experimental_binding_mode_proven,
            "method_validation_status_changed": self.method_validation_status_changed,
            "snapshot_review_only": self.snapshot_review_only,
            "ensemble_persistence_not_inferred": (
                self.ensemble_persistence_not_inferred
            ),
        }

    @classmethod
    def from_dict(cls, data: object) -> "ClaimBoundary":
        values = _require_mapping(data, "ClaimBoundary")
        expected = set(cls.__dataclass_fields__)
        unknown = sorted(str(key) for key in values if key not in expected)
        if unknown:
            raise StrictContractError(
                f"ClaimBoundary has unknown fields: {', '.join(unknown)}"
            )
        missing = sorted(expected - set(values))
        if missing:
            raise StrictContractError(
                f"ClaimBoundary has missing fields: {', '.join(missing)}"
            )
        return cls(**{key: values[key] for key in expected})


@dataclass(frozen=True)
class StageEvidence:
    """One review stage outcome plus whatever the provider recorded."""

    stage: str
    status: ReviewStageStatus
    provider_id: str | None = None
    findings: tuple[str, ...] = ()
    metrics: Mapping[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        _require_nonempty_string(self.stage, "stage_evidence.stage")
        object.__setattr__(
            self,
            "status",
            _require_enum_member(
                self.status, ReviewStageStatus, "stage_evidence.status"
            ),
        )
        if self.provider_id is not None:
            _require_nonempty_string(self.provider_id, "stage_evidence.provider_id")
        object.__setattr__(
            self,
            "findings",
            _require_string_tuple(self.findings, "stage_evidence.findings"),
        )
        object.__setattr__(
            self,
            "metrics",
            dict(_require_mapping(self.metrics, "stage_evidence.metrics")),
        )
        if self.status is ReviewStageStatus.NOT_ASSESSED and self.provider_id:
            raise StrictContractError(
                "stage_evidence NOT_ASSESSED must not name a provider"
            )
        if self.status is not ReviewStageStatus.NOT_ASSESSED and not self.provider_id:
            raise StrictContractError(
                f"stage_evidence {self.status.value} requires provider_id"
            )

    def to_dict(self) -> dict[str, Any]:
        return {
            "stage": self.stage,
            "status": self.status.value,
            "provider_id": self.provider_id,
            "findings": list(self.findings),
            "metrics": dict(self.metrics),
        }


@dataclass(frozen=True)
class ReviewReport:
    """A review outcome bound to one pose, always carrying its limits."""

    report_schema_version: str
    case_id: str
    job_id: str
    pose_id: str
    bundle_digest: str
    verdict: ReviewVerdict
    stages: tuple[StageEvidence, ...]
    claim_boundary: ClaimBoundary
    limitations: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        if self.report_schema_version != REPORT_SCHEMA_VERSION:
            raise StrictContractError(
                f"report_schema_version must be {REPORT_SCHEMA_VERSION!r}, "
                f"got {self.report_schema_version!r}"
            )
        _require_nonempty_string(self.case_id, "report.case_id")
        _require_nonempty_string(self.job_id, "report.job_id")
        _require_nonempty_string(self.pose_id, "report.pose_id")
        _require_nonempty_string(self.bundle_digest, "report.bundle_digest")
        object.__setattr__(
            self,
            "verdict",
            _require_enum_member(self.verdict, ReviewVerdict, "report.verdict"),
        )
        if not isinstance(self.stages, tuple) or not all(
            isinstance(item, StageEvidence) for item in self.stages
        ):
            raise StrictContractError("report.stages must be a tuple of StageEvidence")
        if not self.stages:
            raise StrictContractError("report.stages must not be empty")
        if not isinstance(self.claim_boundary, ClaimBoundary):
            raise StrictContractError("report.claim_boundary must be a ClaimBoundary")
        object.__setattr__(
            self,
            "limitations",
            _require_string_tuple(self.limitations, "report.limitations"),
        )
        if self.verdict is ReviewVerdict.PASS and (
            not self.claim_boundary.pose_suitable_for_medchem_interpretation
        ):
            raise StrictContractError(
                "PASS report must record pose_suitable_for_medchem_interpretation"
            )
        if self.verdict is not ReviewVerdict.PASS and (
            self.claim_boundary.pose_suitable_for_medchem_interpretation
        ):
            raise StrictContractError(
                f"{self.verdict.value} report cannot claim the pose is suitable "
                "for medicinal-chemistry interpretation"
            )

    def stage_status(self, stage: str) -> ReviewStageStatus:
        for item in self.stages:
            if item.stage == stage:
                return item.status
        raise StrictContractError(f"report has no stage named {stage!r}")

    def to_dict(self) -> dict[str, Any]:
        return {
            "report_schema_version": self.report_schema_version,
            "case_id": self.case_id,
            "job_id": self.job_id,
            "pose_id": self.pose_id,
            "bundle_digest": self.bundle_digest,
            "verdict": self.verdict.value,
            "stages": [item.to_dict() for item in self.stages],
            "claim_boundary": self.claim_boundary.to_dict(),
            "limitations": list(self.limitations),
        }


def require_stage_evidence(value: object, stage: str) -> StageEvidence:
    """Guard an injected provider's return value before it reaches a report."""
    if not isinstance(value, StageEvidence):
        raise StrictContractError(
            f"{stage} provider must return a StageEvidence, got {type(value).__name__}"
        )
    if value.stage != stage:
        raise StrictContractError(
            f"{stage} provider returned evidence for stage {value.stage!r}"
        )
    return value


def not_assessed(stage: str, reason: str) -> StageEvidence:
    """Evidence for a stage with no provider injected."""
    return StageEvidence(
        stage=stage,
        status=ReviewStageStatus.NOT_ASSESSED,
        findings=(reason,),
    )


@lru_cache(maxsize=1)
def _report_schema_text() -> str:
    resource = files(SCHEMA_PACKAGE).joinpath(REPORT_SCHEMA_RESOURCE)
    return resource.read_text(encoding="utf-8")


def load_report_schema() -> dict[str, Any]:
    """The packaged report schema, loaded via ``importlib.resources``."""
    schema = json.loads(_report_schema_text())
    if not isinstance(schema, dict):
        raise StrictContractError("packaged report schema must be a JSON object")
    return schema


__all__ = [
    "PINNED_FALSE_CLAIM_FIELDS",
    "REPORT_SCHEMA_RESOURCE",
    "REPORT_SCHEMA_VERSION",
    "SCHEMA_PACKAGE",
    "ClaimBoundary",
    "ReviewReport",
    "ReviewStageStatus",
    "ReviewVerdict",
    "StageEvidence",
    "load_report_schema",
    "not_assessed",
    "require_stage_evidence",
]
