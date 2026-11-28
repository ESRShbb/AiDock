"""Spawn policy for the rigid docking step (OSS-RIGID-2 round 2).

One step exists this round: the docking job's flags-only argv. The allowlist
is never pre-populated — the caller (``RigidRunner``) registers the exact
argv it built from its own job, and the bounded spawn seam enforces an exact
match before any process is created. No docking binary and no shell may lead
an allowlist entry: every entry must start with a flag, so executable names
can never enter the table (structurally, not by enumeration).
"""

from __future__ import annotations

from dataclasses import dataclass

from aidd_docking.core.process import (
    DEFAULT_MAX_STDERR_BYTES,
    DEFAULT_MAX_STDOUT_BYTES,
    DEFAULT_TIMEOUT_SECONDS,
)

RIGID_DOCKING_STEP = "docking"


@dataclass(frozen=True)
class SpawnStepPolicy:
    """Allowlist entry plus timeout and output caps for one step."""

    step: str
    allowed_argv: tuple[str, ...]
    timeout_s: float
    max_stdout_bytes: int
    max_stderr_bytes: int


def _coerce_flags_argv(argv: object) -> tuple[str, ...]:
    if isinstance(argv, str) or not isinstance(argv, (list, tuple)):
        raise ValueError("allowed argv must be a sequence of flag strings")
    if not argv:
        raise ValueError("allowed argv must not be empty")
    items = tuple(argv)
    for item in items:
        if not isinstance(item, str) or not item.strip():
            raise ValueError("allowed argv items must be non-empty strings")
    if not items[0].startswith("--"):
        raise ValueError(
            "allowed argv must lead with a flag; executable names never "
            "enter the allowlist"
        )
    return items


def docking_step_policy(
    allowed_argv: object,
    *,
    timeout_s: float = DEFAULT_TIMEOUT_SECONDS,
    max_stdout_bytes: int = DEFAULT_MAX_STDOUT_BYTES,
    max_stderr_bytes: int = DEFAULT_MAX_STDERR_BYTES,
) -> SpawnStepPolicy:
    """Build the docking step policy from a flags-only argv tuple."""
    argv = _coerce_flags_argv(allowed_argv)
    if isinstance(timeout_s, bool) or not isinstance(timeout_s, (int, float)) or timeout_s <= 0:
        raise ValueError("timeout_s must be a positive number")
    for name, value in (
        ("max_stdout_bytes", max_stdout_bytes),
        ("max_stderr_bytes", max_stderr_bytes),
    ):
        if isinstance(value, bool) or not isinstance(value, int) or value <= 0:
            raise ValueError(f"{name} must be a positive integer")
    return SpawnStepPolicy(
        step=RIGID_DOCKING_STEP,
        allowed_argv=argv,
        timeout_s=float(timeout_s),
        max_stdout_bytes=int(max_stdout_bytes),
        max_stderr_bytes=int(max_stderr_bytes),
    )


__all__ = ["RIGID_DOCKING_STEP", "SpawnStepPolicy", "docking_step_policy"]
