"""Pose sources: producers of verified review bundles.

A package rather than a module because each engine produces its own bundles.
Rigid is the only source in this round; ``local_ifd`` and ``ifd_md`` will add
files here without touching the bundle contract or the Rigid adapter.

Thin package: submodules are imported explicitly by callers, and nothing here
imports the engine layer.
"""

from __future__ import annotations

__all__: tuple[str, ...] = ()
