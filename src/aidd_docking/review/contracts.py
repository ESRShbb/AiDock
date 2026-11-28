"""ReviewArtifactBundle: the wire contract handed to a reviewer.

Planner rounds §6.3 owns the field list below. This module holds bundle wire
types only — request identity, artifact kinds and the schema version
constant. Claim-boundary and science-language types are a separate module and
are not defined here.

The bundle reuses :class:`aidd_docking.core.artifacts.ArtifactRef` rather than
inventing a second path/digest rule. Digest discipline is taken from the
strictest existing source behaviour (every artifact hashed, self digest
checked, symlinks refused) without binding any private validation schema.

``bundle_schema_version`` is a tentative working value, not a frozen one.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Mapping

from aidd_docking.core.artifacts import ArtifactRef, validate_relative_path
from aidd_docking.core.errors import StrictContractError

BUNDLE_SCHEMA_VERSION = "aidd.docking.review.bundle.v0"

REQUIRED_ARTIFACT_KINDS: tuple[str, ...] = (
    "prepared_receptor_pdb",
    "one_pose_sdf",
    "authoritative_ligand_sdf",
    "run_manifest",
    "target_profile",
)

OPTIONAL_ARTIFACT_KINDS: tuple[str, ...] = ("reference_ligand",)

ALLOWED_ARTIFACT_KINDS: tuple[str, ...] = (
    REQUIRED_ARTIFACT_KINDS + OPTIONAL_ARTIFACT_KINDS
)

BUNDLE_FIELDS: tuple[str, ...] = (
    "bundle_schema_version",
    "source_engine_id",
    "source_engine_api_version",
    "source_result_schema_version",
    "case_id",
    "job_id",
    "pose_id",
    "artifacts",
    "protocol_provenance",
    "environment_provenance",
    "source_result_digest",
    "bundle_digest",
)

_SHA256_HEX = frozenset("0123456789abcdef")

_PROVENANCE_PATH_SUFFIX = "_path"
_PROVENANCE_PATH_LIST_SUFFIX = "_paths"


def _require_mapping(data: object, label: str) -> Mapping[str, Any]:
    if not isinstance(data, Mapping):
        raise StrictContractError(f"{label} must be an object")
    return data


def _require_nonempty_string(value: object, field_name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise StrictContractError(f"{field_name} must be a non-empty string")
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


def _require_bundle_schema_version(value: object) -> str:
    if value != BUNDLE_SCHEMA_VERSION:
        raise StrictContractError(
            f"bundle_schema_version must be {BUNDLE_SCHEMA_VERSION!r}, got {value!r}"
        )
    return BUNDLE_SCHEMA_VERSION


def validate_provenance(data: object, field_name: str) -> dict[str, Any]:
    """Validate a provenance mapping, applying relative-path rules to paths.

    Provenance is free-form metadata, but any key that names a path must obey
    the same portable relative-path rule as the wire: absolute paths, drive
    letters, backslashes and ``..`` components are refused so provenance can
    never leak a machine-local location into the bundle.
    """
    values = _require_mapping(data, field_name)
    for key, value in values.items():
        if not isinstance(key, str):
            raise StrictContractError(f"{field_name} keys must be strings")
        label = f"{field_name}.{key}"
        if key == "path" or key.endswith(_PROVENANCE_PATH_SUFFIX):
            validate_relative_path(value, label)
        elif key.endswith(_PROVENANCE_PATH_LIST_SUFFIX):
            if not isinstance(value, (list, tuple)):
                raise StrictContractError(f"{label} must be an array of paths")
            for index, item in enumerate(value):
                validate_relative_path(item, f"{label}[{index}]")
        elif isinstance(value, Mapping):
            validate_provenance(value, label)
    return dict(values)


def _validate_artifacts(artifacts: object) -> tuple[ArtifactRef, ...]:
    if not isinstance(artifacts, tuple) or not all(
        isinstance(item, ArtifactRef) for item in artifacts
    ):
        raise StrictContractError("artifacts must be a tuple of ArtifactRef")
    if not artifacts:
        raise StrictContractError("artifacts must not be empty")

    unknown = sorted(
        {item.kind for item in artifacts if item.kind not in ALLOWED_ARTIFACT_KINDS}
    )
    if unknown:
        raise StrictContractError(
            f"artifacts contain unknown kinds: {', '.join(unknown)}"
        )

    present = {item.kind for item in artifacts}
    missing = [kind for kind in REQUIRED_ARTIFACT_KINDS if kind not in present]
    if missing:
        raise StrictContractError(
            f"artifacts are missing required kinds: {', '.join(missing)}"
        )

    paths = [item.relative_path for item in artifacts]
    duplicates = sorted({path for path in paths if paths.count(path) > 1})
    if duplicates:
        raise StrictContractError(
            f"artifacts have duplicate relative_path entries: {', '.join(duplicates)}"
        )
    return artifacts


@dataclass(frozen=True)
class ReviewArtifactBundle:
    """One reviewable pose plus every artifact needed to review it."""

    bundle_schema_version: str
    source_engine_id: str
    source_engine_api_version: str
    source_result_schema_version: str
    case_id: str
    job_id: str
    pose_id: str
    artifacts: tuple[ArtifactRef, ...]
    protocol_provenance: Mapping[str, Any]
    environment_provenance: Mapping[str, Any]
    source_result_digest: str
    bundle_digest: str

    def __post_init__(self) -> None:
        _require_bundle_schema_version(self.bundle_schema_version)
        _require_nonempty_string(self.source_engine_id, "source_engine_id")
        _require_nonempty_string(
            self.source_engine_api_version, "source_engine_api_version"
        )
        _require_nonempty_string(
            self.source_result_schema_version, "source_result_schema_version"
        )
        _require_nonempty_string(self.case_id, "case_id")
        _require_nonempty_string(self.job_id, "job_id")
        _require_nonempty_string(self.pose_id, "pose_id")
        _validate_artifacts(self.artifacts)
        validate_provenance(self.protocol_provenance, "protocol_provenance")
        validate_provenance(self.environment_provenance, "environment_provenance")
        _require_sha256(self.source_result_digest, "source_result_digest")
        _require_sha256(self.bundle_digest, "bundle_digest")

    def artifact_for_kind(self, kind: str) -> ArtifactRef:
        """The single artifact recorded for ``kind``; fails closed otherwise."""
        matches = [item for item in self.artifacts if item.kind == kind]
        if len(matches) != 1:
            raise StrictContractError(
                f"expected exactly one artifact of kind {kind!r}, got {len(matches)}"
            )
        return matches[0]

    def to_dict(self) -> dict[str, Any]:
        return {
            "bundle_schema_version": self.bundle_schema_version,
            "source_engine_id": self.source_engine_id,
            "source_engine_api_version": self.source_engine_api_version,
            "source_result_schema_version": self.source_result_schema_version,
            "case_id": self.case_id,
            "job_id": self.job_id,
            "pose_id": self.pose_id,
            "artifacts": [item.to_dict() for item in self.artifacts],
            "protocol_provenance": dict(self.protocol_provenance),
            "environment_provenance": dict(self.environment_provenance),
            "source_result_digest": self.source_result_digest,
            "bundle_digest": self.bundle_digest,
        }

    @classmethod
    def from_dict(cls, data: object) -> "ReviewArtifactBundle":
        values = _require_mapping(data, "ReviewArtifactBundle")
        expected = set(BUNDLE_FIELDS)
        unknown = sorted(str(key) for key in values if key not in expected)
        if unknown:
            raise StrictContractError(
                f"ReviewArtifactBundle has unknown fields: {', '.join(unknown)}"
            )
        missing = sorted(expected - set(values))
        if missing:
            raise StrictContractError(
                f"ReviewArtifactBundle has missing fields: {', '.join(missing)}"
            )

        raw_artifacts = values["artifacts"]
        if not isinstance(raw_artifacts, (list, tuple)):
            raise StrictContractError("artifacts must be an array")

        return cls(
            bundle_schema_version=_require_bundle_schema_version(
                values["bundle_schema_version"]
            ),
            source_engine_id=_require_nonempty_string(
                values["source_engine_id"], "source_engine_id"
            ),
            source_engine_api_version=_require_nonempty_string(
                values["source_engine_api_version"], "source_engine_api_version"
            ),
            source_result_schema_version=_require_nonempty_string(
                values["source_result_schema_version"],
                "source_result_schema_version",
            ),
            case_id=_require_nonempty_string(values["case_id"], "case_id"),
            job_id=_require_nonempty_string(values["job_id"], "job_id"),
            pose_id=_require_nonempty_string(values["pose_id"], "pose_id"),
            artifacts=tuple(ArtifactRef.from_dict(item) for item in raw_artifacts),
            protocol_provenance=validate_provenance(
                values["protocol_provenance"], "protocol_provenance"
            ),
            environment_provenance=validate_provenance(
                values["environment_provenance"], "environment_provenance"
            ),
            source_result_digest=_require_sha256(
                values["source_result_digest"], "source_result_digest"
            ),
            bundle_digest=_require_sha256(values["bundle_digest"], "bundle_digest"),
        )


__all__ = [
    "ALLOWED_ARTIFACT_KINDS",
    "BUNDLE_FIELDS",
    "BUNDLE_SCHEMA_VERSION",
    "OPTIONAL_ARTIFACT_KINDS",
    "REQUIRED_ARTIFACT_KINDS",
    "ReviewArtifactBundle",
    "validate_provenance",
]
