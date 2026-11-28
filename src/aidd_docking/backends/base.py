"""Scoring/command adapter layer: the DockingBackend Protocol (audit §5.2).

The Protocol body and its four method signatures are unchanged since the
OSS-RIGID-1 skeleton. ``BackendJob`` / ``BackendCommand`` / ``BackendResult``
now live in ``backends/contracts.py`` (PLANNER decision
``R2-CONTRACTS-LOCATION-R1``) and are imported here so the annotations name
truly importable runtime symbols instead of unresolved forward strings.

A backend must never decide product maturity or recommendation (audit §5.3)
and never carries a parallel authorization switch.
"""

from __future__ import annotations

from typing import Protocol, runtime_checkable

from aidd_docking.backends.contracts import (
    BackendCommand,
    BackendJob,
    BackendResult,
)
from aidd_docking.core.artifacts import ArtifactRef


@runtime_checkable
class DockingBackend(Protocol):
    backend_id: str

    def version(self) -> str: ...
    def build_config(self, job: BackendJob) -> ArtifactRef: ...
    def build_command(self, job: BackendJob, dry_run: bool) -> BackendCommand: ...
    def parse_results(self, command: BackendCommand) -> BackendResult: ...


__all__ = ["DockingBackend"]
