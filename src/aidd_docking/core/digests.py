"""Content digests for the public wire (OSS-RIGID-3 round 1).

Planner rounds §6.1 keeps this module deliberately minimal: byte, file and
canonical-mapping digests only. Bundle-level attestation lives in
``core.attestation``; the artifact loop, path rules and schema gate live in
``review.bundle``. This module must not import the review layer.

Semantics are aligned with the private manifest helpers this package
replaces, but no code was copied from them.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Mapping


def sha256_bytes(data: bytes) -> str:
    """Lowercase hex sha256 of raw bytes."""
    return hashlib.sha256(data).hexdigest()


def sha256_file(path: str | Path) -> str:
    """Lowercase hex sha256 of a file's bytes.

    Reads the bytes and delegates to :func:`sha256_bytes`. Path safety
    (relative-path rules, symlink refusal) is the caller's responsibility.
    """
    return sha256_bytes(Path(path).read_bytes())


def canonical_json(data: Mapping[str, Any]) -> str:
    """Deterministic JSON text: sorted keys, no padding whitespace.

    ``default=str`` keeps the function total for values that json cannot
    serialize natively, so a digest can always be produced.
    """
    return json.dumps(data, sort_keys=True, separators=(",", ":"), default=str)


def canonical_payload_digest(data: Mapping[str, Any]) -> str:
    """Lowercase hex sha256 over the UTF-8 bytes of :func:`canonical_json`."""
    return sha256_bytes(canonical_json(data).encode("utf-8"))


__all__ = [
    "canonical_json",
    "canonical_payload_digest",
    "sha256_bytes",
    "sha256_file",
]
