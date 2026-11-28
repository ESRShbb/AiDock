"""ArtifactRef: the single canonical artifact reference on the public wire.

Audit §8.1: the wire stores a portable relative path plus digest; absolute
paths exist only as non-wire resolved views (see ArtifactRef.resolve_path).
This module owns the canonical relative-path rules reused by
``contracts.DockingRequest.manifest_path``.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Mapping

from aidd_docking.core.errors import StrictContractError

_SHA256_HEX = frozenset("0123456789abcdef")


def _require_mapping(data: object, label: str) -> Mapping[str, Any]:
    if not isinstance(data, Mapping):
        raise StrictContractError(f"{label} must be an object")
    return data


def _require_nonempty_string(value: object, field_name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise StrictContractError(f"{field_name} must be a non-empty string")
    return value


def _require_int(value: object, field_name: str, *, minimum: int = 0) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value < minimum:
        raise StrictContractError(f"{field_name} must be an integer >= {minimum}")
    return value


def validate_relative_path(value: object, field_name: str = "relative_path") -> str:
    """Canonical portable relative-path rule shared across the public wire.

    Rejects: empty/whitespace, null bytes, backslashes, drive letters,
    leading "/", and any "", "." or ".." path component. Returns the value
    unchanged when valid.
    """
    if not isinstance(value, str) or not value.strip():
        raise StrictContractError(f"{field_name} must be a non-empty string")
    if "\x00" in value:
        raise StrictContractError(f"{field_name} must not contain null bytes")
    if "\\" in value:
        raise StrictContractError(f"{field_name} must not contain backslashes")
    if len(value) >= 2 and value[1] == ":":
        raise StrictContractError(f"{field_name} must not contain a drive letter")
    if value.startswith("/"):
        raise StrictContractError(f"{field_name} must be relative (no leading '/')")
    for component in value.split("/"):
        if component in ("", ".", ".."):
            raise StrictContractError(
                f"{field_name} must not contain empty, '.' or '..' components"
            )
    return value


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


@dataclass(frozen=True)
class ArtifactRef:
    """Portable artifact reference (audit §8.1 minimum wire fields)."""

    kind: str
    relative_path: str
    sha256: str
    size_bytes: int
    media_type: str
    producer: str
    schema_id: str | None = None

    def __post_init__(self) -> None:
        _require_nonempty_string(self.kind, "artifact.kind")
        validate_relative_path(self.relative_path, "artifact.relative_path")
        _require_sha256(self.sha256, "artifact.sha256")
        _require_int(self.size_bytes, "artifact.size_bytes")
        _require_nonempty_string(self.media_type, "artifact.media_type")
        _require_nonempty_string(self.producer, "artifact.producer")
        if self.schema_id is not None:
            _require_nonempty_string(self.schema_id, "artifact.schema_id")

    def to_dict(self) -> dict[str, Any]:
        return {
            "kind": self.kind,
            "relative_path": self.relative_path,
            "sha256": self.sha256,
            "size_bytes": self.size_bytes,
            "media_type": self.media_type,
            "schema_id": self.schema_id,
            "producer": self.producer,
        }

    @classmethod
    def from_dict(cls, data: object) -> "ArtifactRef":
        values = _require_mapping(data, "ArtifactRef")
        required = {"kind", "relative_path", "sha256", "size_bytes", "media_type", "producer"}
        optional = {"schema_id"}
        unknown = sorted(str(key) for key in values if key not in required and key not in optional)
        missing = sorted(required - set(values))
        if unknown:
            raise StrictContractError(f"ArtifactRef has unknown fields: {', '.join(unknown)}")
        if missing:
            raise StrictContractError(f"ArtifactRef has missing fields: {', '.join(missing)}")
        schema_id = values.get("schema_id")
        return cls(
            kind=_require_nonempty_string(values["kind"], "artifact.kind"),
            relative_path=validate_relative_path(
                values["relative_path"], "artifact.relative_path"
            ),
            sha256=_require_sha256(values["sha256"], "artifact.sha256"),
            size_bytes=_require_int(values["size_bytes"], "artifact.size_bytes"),
            media_type=_require_nonempty_string(values["media_type"], "artifact.media_type"),
            producer=_require_nonempty_string(values["producer"], "artifact.producer"),
            schema_id=(
                None
                if schema_id is None
                else _require_nonempty_string(schema_id, "artifact.schema_id")
            ),
        )

    def resolve_path(self, root: str | Path) -> Path:
        """Return the absolute resolved view of this artifact under ``root``.

        Non-wire convenience view only. Fails closed on symlinked artifact
        paths, missing files, and invalid roots.
        """
        root_path = Path(root)
        if not root_path.is_dir():
            raise StrictContractError(
                "artifact.resolve_path root must be an existing directory"
            )
        candidate = root_path / self.relative_path
        if candidate.is_symlink():
            raise StrictContractError(
                f"artifact path must not be a symlink: {self.relative_path}"
            )
        if not candidate.exists():
            raise FileNotFoundError(
                f"artifact path does not exist under root: {self.relative_path}"
            )
        return candidate.resolve()


__all__ = ["ArtifactRef", "validate_relative_path"]
