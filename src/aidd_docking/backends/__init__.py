"""Scoring/command adapter layer (audit §5.2).

Re-exports the ``DockingBackend`` Protocol and the three backend wire types.
Round 1 also ships the Vina adapter (``backends/vina.py``) and the static
backend registry (``backends/registry.py``).
"""

from aidd_docking.backends.base import DockingBackend
from aidd_docking.backends.contracts import (
    BackendCommand,
    BackendJob,
    BackendResult,
)

__all__ = [
    "BackendCommand",
    "BackendJob",
    "BackendResult",
    "DockingBackend",
]
