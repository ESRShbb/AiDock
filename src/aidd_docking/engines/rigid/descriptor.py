"""RigidDescriptor: built-in Rigid capability metadata (descriptor only).

P1-03-R1 §4.5: the declared values below copy the repository's known frozen
product state (master plan §7.2). They are NOT "repaired" into
validated/recommended, and ``engine_available=true`` does not authorize
execution. This module is deliberately not an EnginePlugin implementation and
provides no runnable code path; the round-1 operations list contains the
capability query only.
"""

from __future__ import annotations

from dataclasses import dataclass

from aidd_docking.core.capabilities import EngineCapability
from aidd_docking.core.errors import StrictContractError

RIGID_ENGINE_ID = "rigid"
RIGID_DESCRIPTOR_API_VERSION = "rigid-descriptor-v0"


@dataclass(frozen=True)
class RigidDescriptor:
    """Built-in Rigid descriptor: ``engine_id`` / ``api_version`` / ``capability()``."""

    engine_id: str = RIGID_ENGINE_ID
    api_version: str = RIGID_DESCRIPTOR_API_VERSION

    def __post_init__(self) -> None:
        if self.engine_id != RIGID_ENGINE_ID:
            raise StrictContractError(
                f"RigidDescriptor.engine_id must be {RIGID_ENGINE_ID!r}, "
                f"got {self.engine_id!r}"
            )
        if self.api_version != RIGID_DESCRIPTOR_API_VERSION:
            raise StrictContractError(
                f"RigidDescriptor.api_version must be "
                f"{RIGID_DESCRIPTOR_API_VERSION!r}, got {self.api_version!r}"
            )

    def capability(self) -> EngineCapability:
        return EngineCapability(
            engine_id=RIGID_ENGINE_ID,
            api_version=RIGID_DESCRIPTOR_API_VERSION,
            installed=True,
            loadable=True,
            engine_available=True,
            engineering_status="engineering_implemented",
            real_backend_status="real_backend_smoke_passed",
            method_validation_status="method_validation_failed",
            validated=False,
            recommended=False,
            maturity="experimental",
            supported_operations=("capability",),
            required_external_tools=("vina",),
            limitations=(
                "experimental research preview",
                "execute not implemented in OSS-RIGID-1",
                "engine_available does not authorize execution",
            ),
        )


__all__ = ["RIGID_DESCRIPTOR_API_VERSION", "RIGID_ENGINE_ID", "RigidDescriptor"]
