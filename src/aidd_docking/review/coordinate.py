"""Coordinate-stage provider seam (OSS-RIGID-3 round 2).

This module declares the seam only. It contains no structure parsing, no
distance geometry and no pocket-occupancy computation: an implementation
arrives with the QC backends in a later, separately authorized round.

With no provider injected the stage is ``NOT_ASSESSED``, which caps the
workflow verdict at ``INCONCLUSIVE``. A missing provider is never read as a
silent pass.
"""

from __future__ import annotations

from pathlib import Path
from typing import Protocol, runtime_checkable

from aidd_docking.review.claims import (
    StageEvidence,
    not_assessed,
    require_stage_evidence,
)
from aidd_docking.review.contracts import ReviewArtifactBundle

COORDINATE_STAGE = "coordinate"

NO_PROVIDER_REASON = (
    "no coordinate provider injected; pose geometry and pocket occupancy were "
    "not assessed"
)


@runtime_checkable
class CoordinateProvider(Protocol):
    """Reads the pose and receptor from a bundle and reports geometry facts."""

    provider_id: str

    def assess_coordinates(
        self, bundle: ReviewArtifactBundle, *, root_dir: Path
    ) -> StageEvidence: ...


def assess_coordinates(
    bundle: ReviewArtifactBundle,
    *,
    root_dir: str | Path,
    provider: CoordinateProvider | None = None,
) -> StageEvidence:
    """Run the coordinate stage, or record that it was not assessed."""
    if provider is None:
        return not_assessed(COORDINATE_STAGE, NO_PROVIDER_REASON)
    evidence = provider.assess_coordinates(bundle, root_dir=Path(root_dir))
    return require_stage_evidence(evidence, COORDINATE_STAGE)


__all__ = [
    "COORDINATE_STAGE",
    "NO_PROVIDER_REASON",
    "CoordinateProvider",
    "assess_coordinates",
]
