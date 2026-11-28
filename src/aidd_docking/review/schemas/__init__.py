"""Packaged JSON schemas for the public review wire.

Schema documents live inside this package and are loaded with
``importlib.resources`` (planner rounds §4.2). They are never located by
walking up from ``__file__``, by a repository-root relative path, or by a
URL, so the loader keeps working wherever the package is installed from.

Round 1 ships ``review_artifact_bundle.v0.json`` only.
"""

from __future__ import annotations

__all__: tuple[str, ...] = ()
