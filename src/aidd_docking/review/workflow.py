"""Reviewer skeleton: consume a verified bundle, emit a bounded report.

Planner rounds §10.3.3. The workflow only orchestrates; every fact comes from
an injected provider, and no QC backend is implemented or called here.

Verdict rules, in order:

* any verdict-capping stage ``FAIL`` -> ``FAIL``
* any verdict-capping stage ``NOT_ASSESSED`` -> ``INCONCLUSIVE``, never ``PASS``
* all three capping stages ``PASS`` -> ``PASS``

The visual stage is fixed at ``NOT_ASSESSED`` for this whole phase: there is
no deterministic scene contract yet, so it is recorded as a limitation rather
than being scored. It is deliberately not a capping stage, otherwise no
verdict other than ``INCONCLUSIVE`` could ever be reached.

A ``PASS`` here means the injected providers found nothing disqualifying
about one pose. It does not move any engine's method-validation state, which
is why every report carries a ``ClaimBoundary``.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Mapping

from aidd_docking.core.errors import StrictContractError
from aidd_docking.review.claims import (
    ClaimBoundary,
    REPORT_SCHEMA_VERSION,
    ReviewReport,
    ReviewStageStatus,
    ReviewVerdict,
    StageEvidence,
    load_report_schema,
    not_assessed,
)
from aidd_docking.review.contracts import ReviewArtifactBundle
from aidd_docking.review.coordinate import (
    COORDINATE_STAGE,
    CoordinateProvider,
    assess_coordinates,
)
from aidd_docking.review.interactions import (
    INTERACTION_STAGE,
    InteractionProvider,
    InteractionProviderUnavailableError,
    assess_interactions,
)
from aidd_docking.review.pose_materialization import (
    POSE_MATERIALIZATION_STAGE,
    PoseMaterializationProvider,
    assess_pose_materialization,
)

VISUAL_STAGE = "visual"

VISUAL_NOT_ASSESSED_REASON = (
    "visual stage deferred for this phase; no deterministic scene contract "
    "exists, so no figure-level evidence was produced"
)

#: Stages whose outcome can hold the verdict below PASS.
VERDICT_CAPPING_STAGES: tuple[str, ...] = (
    COORDINATE_STAGE,
    INTERACTION_STAGE,
    POSE_MATERIALIZATION_STAGE,
)

REVIEW_STAGES: tuple[str, ...] = VERDICT_CAPPING_STAGES + (VISUAL_STAGE,)


def visual_stage_evidence() -> StageEvidence:
    """The visual stage, fixed at NOT_ASSESSED for this phase."""
    return not_assessed(VISUAL_STAGE, VISUAL_NOT_ASSESSED_REASON)


def validate_report_document(data: Mapping[str, Any]) -> None:
    """Gate a report document against the packaged report schema."""
    if not isinstance(data, Mapping):
        raise StrictContractError("review report must be an object")
    schema = load_report_schema()
    properties = schema.get("properties") or {}
    required = tuple(schema.get("required") or ())

    if schema.get("additionalProperties") is False:
        unknown = sorted(str(key) for key in data if key not in properties)
        if unknown:
            raise StrictContractError(
                f"review report has unknown top-level fields: {', '.join(unknown)}"
            )

    missing = sorted(field_name for field_name in required if field_name not in data)
    if missing:
        raise StrictContractError(
            f"review report has missing top-level fields: {', '.join(missing)}"
        )

    expected_version = (properties.get("report_schema_version") or {}).get("const")
    if expected_version is not None and (
        data.get("report_schema_version") != expected_version
    ):
        raise StrictContractError(
            "unknown report_schema_version "
            f"{data.get('report_schema_version')!r}; this build implements "
            f"{expected_version!r}"
        )

    claim_schema = properties.get("claim_boundary") or {}
    claim_properties = claim_schema.get("properties") or {}
    claim_boundary = data.get("claim_boundary")
    if not isinstance(claim_boundary, Mapping):
        raise StrictContractError("review report claim_boundary must be an object")
    for name, declared in claim_properties.items():
        if "const" not in declared:
            continue
        if claim_boundary.get(name) != declared["const"]:
            raise StrictContractError(
                f"claim_boundary.{name} must be {declared['const']!r}"
            )


class ReviewWorkflow:
    """Runs the review stages for one verified bundle."""

    def __init__(
        self,
        *,
        coordinate_provider: CoordinateProvider | None = None,
        interaction_provider: InteractionProvider | None = None,
        pose_materialization_provider: PoseMaterializationProvider | None = None,
    ) -> None:
        self.coordinate_provider = coordinate_provider
        self.interaction_provider = interaction_provider
        self.pose_materialization_provider = pose_materialization_provider

    def review(
        self, bundle: ReviewArtifactBundle, *, root_dir: str | Path
    ) -> ReviewReport:
        """Review one verified bundle.

        ``bundle`` must be a :class:`ReviewArtifactBundle` obtained from
        ``review.bundle.verify_bundle`` or from a source adapter, so the
        artifact digests were already checked against the files on disk.
        """
        if not isinstance(bundle, ReviewArtifactBundle):
            raise StrictContractError(
                "review requires a verified ReviewArtifactBundle"
            )
        root = Path(root_dir)

        stages = (
            assess_coordinates(
                bundle, root_dir=root, provider=self.coordinate_provider
            ),
            self._assess_interactions(bundle, root),
            assess_pose_materialization(
                bundle, root_dir=root, provider=self.pose_materialization_provider
            ),
            visual_stage_evidence(),
        )

        verdict = self._verdict(stages)
        report = ReviewReport(
            report_schema_version=REPORT_SCHEMA_VERSION,
            case_id=bundle.case_id,
            job_id=bundle.job_id,
            pose_id=bundle.pose_id,
            bundle_digest=bundle.bundle_digest,
            verdict=verdict,
            stages=stages,
            claim_boundary=ClaimBoundary(
                pose_suitable_for_medchem_interpretation=(
                    verdict is ReviewVerdict.PASS
                ),
            ),
            limitations=self._limitations(stages),
        )
        validate_report_document(report.to_dict())
        return report

    def _assess_interactions(
        self, bundle: ReviewArtifactBundle, root: Path
    ) -> StageEvidence:
        """Record an unavailable optional backend as NOT_ASSESSED, not as a pass."""
        try:
            return assess_interactions(
                bundle, root_dir=root, provider=self.interaction_provider
            )
        except InteractionProviderUnavailableError as exc:
            return not_assessed(
                INTERACTION_STAGE,
                f"interaction provider unavailable: {exc.message}",
            )

    @staticmethod
    def _verdict(stages: tuple[StageEvidence, ...]) -> ReviewVerdict:
        capping = [item for item in stages if item.stage in VERDICT_CAPPING_STAGES]
        if any(item.status is ReviewStageStatus.FAIL for item in capping):
            return ReviewVerdict.FAIL
        if any(item.status is ReviewStageStatus.NOT_ASSESSED for item in capping):
            return ReviewVerdict.INCONCLUSIVE
        return ReviewVerdict.PASS

    @staticmethod
    def _limitations(stages: tuple[StageEvidence, ...]) -> tuple[str, ...]:
        limitations = [
            f"{item.stage} stage NOT_ASSESSED"
            for item in stages
            if item.status is ReviewStageStatus.NOT_ASSESSED
            and item.stage in VERDICT_CAPPING_STAGES
        ]
        limitations.append(VISUAL_NOT_ASSESSED_REASON)
        limitations.append(
            "a review verdict does not change any engine method-validation status"
        )
        return tuple(limitations)


__all__ = [
    "REVIEW_STAGES",
    "VERDICT_CAPPING_STAGES",
    "VISUAL_NOT_ASSESSED_REASON",
    "VISUAL_STAGE",
    "ReviewWorkflow",
    "validate_report_document",
    "visual_stage_evidence",
]
