"""Interaction-stage provider seam (OSS-RIGID-3 round 2).

This module declares the seam only. Importing it must stay cheap and must
never load an interaction backend, so no optional dependency is imported here
at any point — not lazily either, since no implementation exists in this
round.

``InteractionProviderUnavailableError`` gives a future backend a stable way to
report that its optional dependency is absent, without adding a code to the
``core.errors`` table.

With no provider injected the stage is ``NOT_ASSESSED``, which caps the
workflow verdict at ``INCONCLUSIVE``. Distance proximity alone would not be
an interaction claim in any case.
"""

from __future__ import annotations

from pathlib import Path
from typing import Protocol, runtime_checkable

from aidd_docking.core.errors import StrictContractError
from aidd_docking.review.claims import (
    StageEvidence,
    not_assessed,
    require_stage_evidence,
)
from aidd_docking.review.contracts import ReviewArtifactBundle

INTERACTION_STAGE = "interaction"

NO_PROVIDER_REASON = (
    "no interaction provider injected; contacts and interaction classes were "
    "not assessed"
)


class InteractionProviderUnavailableError(StrictContractError):
    """An interaction backend was requested but its dependency is absent."""


@runtime_checkable
class InteractionProvider(Protocol):
    """Reports interaction facts for the pose recorded in a bundle."""

    provider_id: str

    def assess_interactions(
        self, bundle: ReviewArtifactBundle, *, root_dir: Path
    ) -> StageEvidence: ...


def assess_interactions(
    bundle: ReviewArtifactBundle,
    *,
    root_dir: str | Path,
    provider: InteractionProvider | None = None,
) -> StageEvidence:
    """Run the interaction stage, or record that it was not assessed."""
    if provider is None:
        return not_assessed(INTERACTION_STAGE, NO_PROVIDER_REASON)
    evidence = provider.assess_interactions(bundle, root_dir=Path(root_dir))
    return require_stage_evidence(evidence, INTERACTION_STAGE)


__all__ = [
    "INTERACTION_STAGE",
    "NO_PROVIDER_REASON",
    "InteractionProvider",
    "InteractionProviderUnavailableError",
    "assess_interactions",
]
