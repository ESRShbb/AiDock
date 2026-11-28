"""EnginePlugin: product-level plugin Protocol (audit §5.1, verbatim shape).

Round 1: skeleton Protocol only. No production implementation ships in this
round; ``RigidDescriptor`` is a capability descriptor, not an EnginePlugin.
Plugin implementations must receive authorization exclusively through the
core ``AuthorizationPolicy`` argument of ``dry_run`` / ``execute``.
"""

from __future__ import annotations

from typing import Protocol, runtime_checkable

from aidd_docking.core.authorization import AuthorizationPolicy
from aidd_docking.core.capabilities import EngineCapability
from aidd_docking.core.contracts import (
    DockingRequest,
    DryRunResult,
    ExecutionResult,
    PlanResult,
)


@runtime_checkable
class EnginePlugin(Protocol):
    engine_id: str
    api_version: str

    def capability(self) -> EngineCapability: ...
    def plan(self, request: DockingRequest) -> PlanResult: ...
    def dry_run(
        self,
        request: DockingRequest,
        authorization: AuthorizationPolicy,
    ) -> DryRunResult: ...
    def execute(
        self,
        request: DockingRequest,
        authorization: AuthorizationPolicy,
    ) -> ExecutionResult: ...


__all__ = ["EnginePlugin"]
