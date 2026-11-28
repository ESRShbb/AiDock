"""Read, verify and write ReviewArtifactBundle documents.

Planner rounds §6.2 splits the work: wire types live in
``review.contracts``, digest primitives in ``core.digests``, the bundle-level
digest in ``core.attestation``, and this module owns the packaged schema
gate plus the artifact loop.

Verification is intentionally three independent gates, all mandatory:

1. the packaged schema gate (unknown or missing top-level fields, unknown
   ``bundle_schema_version``),
2. the wire contract (typed fields, portable relative paths, required
   artifact kinds) and the recomputed ``bundle_digest``,
3. the filesystem: every artifact is refused if it is a symlink, missing,
   escapes the bundle root, or disagrees with its recorded size and digest.

Hashing only the bundle document would be weaker than the strictest existing
source, so the artifact loop is never skipped.
"""

from __future__ import annotations

import json
from functools import lru_cache
from importlib.resources import files
from pathlib import Path
from typing import Any, Mapping

from aidd_docking.core.attestation import (
    BUNDLE_DIGEST_FIELD,
    attest_bundle,
    verify_bundle_attestation,
)
from aidd_docking.core.digests import canonical_json, sha256_file
from aidd_docking.core.errors import StrictContractError
from aidd_docking.review.contracts import ReviewArtifactBundle

SCHEMA_PACKAGE = "aidd_docking.review.schemas"
BUNDLE_SCHEMA_RESOURCE = "review_artifact_bundle.v0.json"


@lru_cache(maxsize=1)
def _bundle_schema_text() -> str:
    resource = files(SCHEMA_PACKAGE).joinpath(BUNDLE_SCHEMA_RESOURCE)
    return resource.read_text(encoding="utf-8")


def load_bundle_schema() -> dict[str, Any]:
    """The packaged bundle schema, loaded via ``importlib.resources``."""
    schema = json.loads(_bundle_schema_text())
    if not isinstance(schema, dict):
        raise StrictContractError("packaged bundle schema must be a JSON object")
    return schema


def _require_mapping(data: object, label: str) -> Mapping[str, Any]:
    if not isinstance(data, Mapping):
        raise StrictContractError(f"{label} must be an object")
    return data


def _schema_gate(data: Mapping[str, Any]) -> None:
    """Structural gate driven by the packaged schema document."""
    schema = load_bundle_schema()
    properties = schema.get("properties") or {}
    required = tuple(schema.get("required") or ())

    if schema.get("additionalProperties") is False:
        unknown = sorted(str(key) for key in data if key not in properties)
        if unknown:
            raise StrictContractError(
                f"bundle has unknown top-level fields: {', '.join(unknown)}"
            )

    missing = sorted(field for field in required if field not in data)
    if missing:
        raise StrictContractError(
            f"bundle has missing top-level fields: {', '.join(missing)}"
        )

    expected_version = (properties.get("bundle_schema_version") or {}).get("const")
    recorded_version = data.get("bundle_schema_version")
    if expected_version is not None and recorded_version != expected_version:
        raise StrictContractError(
            "unknown bundle_schema_version "
            f"{recorded_version!r}; this build implements {expected_version!r}"
        )


def _resolve_bundle_root(root_dir: str | Path) -> Path:
    root = Path(root_dir)
    if not root.is_dir():
        raise StrictContractError("bundle root_dir must be an existing directory")
    return root.resolve()


def _verify_artifact_files(bundle: ReviewArtifactBundle, root_dir: str | Path) -> None:
    root = _resolve_bundle_root(root_dir)
    for artifact in bundle.artifacts:
        try:
            resolved = artifact.resolve_path(root)
        except FileNotFoundError as exc:
            raise StrictContractError(
                f"bundle artifact file is missing: {artifact.relative_path}"
            ) from exc
        if not resolved.is_relative_to(root):
            raise StrictContractError(
                f"bundle artifact escapes the bundle root: {artifact.relative_path}"
            )
        if not resolved.is_file():
            raise StrictContractError(
                f"bundle artifact must be a regular file: {artifact.relative_path}"
            )
        actual_size = resolved.stat().st_size
        if actual_size != artifact.size_bytes:
            raise StrictContractError(
                f"bundle artifact size mismatch for {artifact.relative_path}: "
                f"recorded {artifact.size_bytes}, found {actual_size}"
            )
        actual_digest = sha256_file(resolved)
        if actual_digest != artifact.sha256:
            raise StrictContractError(
                f"bundle artifact digest mismatch for {artifact.relative_path}: "
                f"recorded {artifact.sha256}, found {actual_digest}"
            )


def verify_bundle(
    data: Mapping[str, Any], root_dir: str | Path
) -> ReviewArtifactBundle:
    """Fully verify a bundle document against the files under ``root_dir``."""
    values = _require_mapping(data, "bundle")
    _schema_gate(values)
    bundle = ReviewArtifactBundle.from_dict(values)
    verify_bundle_attestation(values)
    _verify_artifact_files(bundle, root_dir)
    return bundle


def read_bundle_file(
    bundle_path: str | Path, root_dir: str | Path | None = None
) -> ReviewArtifactBundle:
    """Read a bundle document from disk and verify it.

    ``root_dir`` defaults to the directory holding the document.
    """
    path = Path(bundle_path)
    if path.is_symlink():
        raise StrictContractError(f"bundle document must not be a symlink: {path.name}")
    if not path.is_file():
        raise StrictContractError(f"bundle document does not exist: {path.name}")
    data = json.loads(path.read_text(encoding="utf-8"))
    root = path.parent if root_dir is None else root_dir
    return verify_bundle(_require_mapping(data, "bundle"), root)


def write_bundle_file(
    data: Mapping[str, Any],
    bundle_path: str | Path,
    *,
    root_dir: str | Path | None = None,
) -> dict[str, Any]:
    """Attest ``data``, validate it, and write it as canonical JSON.

    ``root_dir`` opts into the full artifact loop before writing, so an
    invalid bundle is never produced.
    """
    attested = attest_bundle(data)
    if root_dir is None:
        _schema_gate(attested)
        ReviewArtifactBundle.from_dict(attested)
        verify_bundle_attestation(attested)
    else:
        verify_bundle(attested, root_dir)
    Path(bundle_path).write_text(canonical_json(attested) + "\n", encoding="utf-8")
    return attested


__all__ = [
    "BUNDLE_DIGEST_FIELD",
    "BUNDLE_SCHEMA_RESOURCE",
    "SCHEMA_PACKAGE",
    "load_bundle_schema",
    "read_bundle_file",
    "verify_bundle",
    "write_bundle_file",
]
