"""Pose-materialization provider seam (OSS-RIGID-3 round 2).

The stage answers whether the reviewed pose file really carries the chemistry
the bundle declares as authoritative. This module declares the seam only: no
chemistry toolkit is imported, and no format conversion happens here or in
the Rigid adapter this round.

With no provider injected the stage is ``NOT_ASSESSED``, which caps the
workflow verdict at ``INCONCLUSIVE``.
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

POSE_MATERIALIZATION_STAGE = "pose_materialization"

NO_PROVIDER_REASON = (
    "no pose materialization provider injected; agreement between the pose "
    "file and the authoritative ligand was not assessed"
)


@runtime_checkable
class PoseMaterializationProvider(Protocol):
    """Compares the reviewed pose against the authoritative ligand record."""

    provider_id: str

    def assess_pose_materialization(
        self, bundle: ReviewArtifactBundle, *, root_dir: Path
    ) -> StageEvidence: ...


def assess_pose_materialization(
    bundle: ReviewArtifactBundle,
    *,
    root_dir: str | Path,
    provider: PoseMaterializationProvider | None = None,
) -> StageEvidence:
    """Run the pose-materialization stage, or record that it was not assessed."""
    if provider is None:
        return not_assessed(POSE_MATERIALIZATION_STAGE, NO_PROVIDER_REASON)
    evidence = provider.assess_pose_materialization(bundle, root_dir=Path(root_dir))
    return require_stage_evidence(evidence, POSE_MATERIALIZATION_STAGE)


__all__ = [
    "NO_PROVIDER_REASON",
    "POSE_MATERIALIZATION_STAGE",
    "PoseMaterializationProvider",
    "assess_pose_materialization",
]
