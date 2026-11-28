"""Bundle attestation over canonical payload digests (OSS-RIGID-3 round 1).

Planner rounds §6.2: ``attest_bundle`` writes ``bundle_digest`` over the
canonical payload with that one key excluded, and
``verify_bundle_attestation`` recomputes it and fails closed on mismatch.

Two properties are deliberate. No private validation schema is bound here, so
attestation stays usable by any producer of the public review wire. And
verification is never weakened to "hash one JSON file" — the artifact loop in
``review.bundle`` remains a separate, mandatory check.
"""

from __future__ import annotations

from typing import Any, Mapping

from aidd_docking.core.digests import canonical_payload_digest
from aidd_docking.core.errors import StrictContractError

BUNDLE_DIGEST_FIELD = "bundle_digest"

_SHA256_HEX = frozenset("0123456789abcdef")


def _require_mapping(data: object) -> Mapping[str, Any]:
    if not isinstance(data, Mapping):
        raise StrictContractError("attested payload must be an object")
    return data


def _require_sha256(value: object, field_name: str) -> str:
    if (
        not isinstance(value, str)
        or len(value) != 64
        or any(char not in _SHA256_HEX for char in value)
    ):
        raise StrictContractError(
            f"{field_name} must be a 64-character lowercase hex sha256"
        )
    return value


def attestation_payload(data: Mapping[str, Any]) -> dict[str, Any]:
    """The attested body: every key except ``bundle_digest``."""
    return {
        key: value
        for key, value in _require_mapping(data).items()
        if key != BUNDLE_DIGEST_FIELD
    }


def expected_bundle_digest(data: Mapping[str, Any]) -> str:
    """The digest ``data`` should carry, ignoring any digest already present."""
    return canonical_payload_digest(attestation_payload(data))


def attest_bundle(data: Mapping[str, Any]) -> dict[str, Any]:
    """Return a copy of ``data`` carrying a freshly computed ``bundle_digest``.

    Any digest already present is discarded before hashing, which makes
    re-attesting an attested payload idempotent.
    """
    body = attestation_payload(data)
    attested = dict(body)
    attested[BUNDLE_DIGEST_FIELD] = canonical_payload_digest(body)
    return attested


def verify_bundle_attestation(data: Mapping[str, Any]) -> str:
    """Recompute ``bundle_digest`` and compare; raise on any mismatch."""
    values = _require_mapping(data)
    recorded = _require_sha256(values.get(BUNDLE_DIGEST_FIELD), BUNDLE_DIGEST_FIELD)
    expected = canonical_payload_digest(attestation_payload(values))
    if recorded != expected:
        raise StrictContractError(
            "bundle_digest does not match the recomputed canonical payload digest"
        )
    return recorded


__all__ = [
    "BUNDLE_DIGEST_FIELD",
    "attest_bundle",
    "attestation_payload",
    "expected_bundle_digest",
    "verify_bundle_attestation",
]
