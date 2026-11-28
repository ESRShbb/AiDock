"""Target profile initialization: fill what is verifiable, ask for the rest.

Planner rounds §12.3.1. A target profile says what a pocket is and what a
review should look for. Most of that is a scientific judgement, so this module
draws a hard line between the two kinds of field.

Filled automatically, because each one is either recomputed from a file or
handed over by the caller and recorded verbatim:

* ``receptor_sha256`` and ``receptor_size_bytes`` — computed from the receptor
  file itself
* ``receptor_id`` and ``target_id`` — supplied by the caller
* ``pocket`` and ``grid`` metadata — numbers or a box the caller already has
* a non-conclusive default for interaction classes — an empty
  ``enabled_classes`` list plus ``classes_status = "non_conclusive"``

Never filled automatically, and listed in ``human_input_required`` instead:

* key residue anchors
* ligand SMARTS anchors
* ``required_for_pass``
* structure-activity interpretation
* any conclusion that a binding mode is established

A distance hit is not an interaction. Proximity observations are recorded in
``proximity_only_observations`` and may never appear in ``enabled_classes``;
:func:`validate_target_profile` refuses a profile that promotes one.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Iterable, Mapping

from aidd_docking.core.artifacts import ArtifactRef, validate_relative_path
from aidd_docking.core.digests import canonical_json, sha256_file
from aidd_docking.core.errors import StrictContractError

PROFILE_SCHEMA_VERSION = "aidd.docking.review.target_profile.v0"

TARGET_PROFILE_ARTIFACT_KIND = "target_profile"
TARGET_PROFILE_MEDIA_TYPE = "application/json"
TARGET_PROFILE_PRODUCER = "review_profile_init"

#: Interaction classes are non-conclusive until a person reviews them.
CLASSES_STATUS_NON_CONCLUSIVE = "non_conclusive"
CLASSES_STATUS_HUMAN_PROVIDED = "human_provided"
CLASSES_STATUS_VALUES: tuple[str, ...] = (
    CLASSES_STATUS_NON_CONCLUSIVE,
    CLASSES_STATUS_HUMAN_PROVIDED,
)

#: A distance hit may be recorded under this label only, never promoted.
PROXIMITY_ONLY_CLASS = "proximity_only"

#: The five judgements profile init must never make on its own.
HUMAN_INPUT_FIELDS: tuple[str, ...] = (
    "pocket_residue_anchors",
    "ligand_smarts_anchors",
    "required_for_pass",
    "sar_interpretation",
    "binding_mode_established",
)

PROFILE_FIELDS: tuple[str, ...] = (
    "profile_schema_version",
    "target_id",
    "receptor_id",
    "receptor_sha256",
    "receptor_relative_path",
    "receptor_size_bytes",
    "pocket",
    "grid",
    "interaction",
    "human_input_required",
)

INTERACTION_FIELDS: tuple[str, ...] = (
    "classes_status",
    "enabled_classes",
    "proximity_only_observations",
)

#: Metadata keys that would smuggle one of the five judgements into an
#: automatically generated profile. Matched exactly, so neighbouring numeric
#: pocket settings such as ``minimum_contact_residues`` stay usable.
FORBIDDEN_METADATA_KEYS: frozenset[str] = frozenset(
    {
        "anchor",
        "anchors",
        "binding_mode",
        "binding_mode_established",
        "binding_mode_proven",
        "enabled_classes",
        "expected_interaction_types",
        "experimental_sar",
        "ligand_smarts",
        "ligand_smarts_anchors",
        "ligand_smarts_atom_indices",
        "pocket_residue_anchors",
        "pocket_residues",
        "required_for_pass",
        "residue_anchors",
        "residue_ref",
        "residues",
        "sar",
        "sar_interpretation",
        "smarts",
    }
)


def _require_mapping(data: object, label: str) -> Mapping[str, Any]:
    if not isinstance(data, Mapping):
        raise StrictContractError(f"{label} must be an object")
    return data


def _require_nonempty_string(value: object, field_name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise StrictContractError(f"{field_name} must be a non-empty string")
    return value


def _require_optional_target_id(value: object) -> str | None:
    """A target id is supplied or absent; it is never derived from a filename."""
    if value is None:
        return None
    return _require_nonempty_string(value, "profile.target_id")


def _require_hex64(value: object, field_name: str) -> str:
    if (
        not isinstance(value, str)
        or len(value) != 64
        or value.strip("0123456789abcdef")
    ):
        raise StrictContractError(f"{field_name} must be a lowercase sha256 hex digest")
    return value


def _require_string_list(value: object, field_name: str) -> list[str]:
    if isinstance(value, str) or not isinstance(value, (list, tuple)):
        raise StrictContractError(f"{field_name} must be an array of strings")
    return [_require_nonempty_string(item, f"{field_name}[]") for item in value]


def _reject_forbidden_keys(data: object, label: str) -> Any:
    """Refuse caller metadata that carries one of the five judgements."""
    if isinstance(data, Mapping):
        for key, value in data.items():
            if not isinstance(key, str):
                raise StrictContractError(f"{label} keys must be strings")
            if key in FORBIDDEN_METADATA_KEYS:
                raise StrictContractError(
                    f"{label} must not carry {key!r}: residue and SMARTS anchors, "
                    "required_for_pass, structure-activity interpretation and "
                    "binding-mode conclusions are human input, not metadata"
                )
            _reject_forbidden_keys(value, f"{label}.{key}")
        return dict(data)
    if isinstance(data, (list, tuple)):
        return [_reject_forbidden_keys(item, f"{label}[]") for item in data]
    return data


def _receptor_facts(
    receptor_path: str | Path, root_dir: str | Path | None
) -> tuple[str, str, int]:
    path = Path(receptor_path)
    if path.is_symlink():
        raise StrictContractError(
            f"receptor must not be a symlink: {path.name}"
        )
    if not path.is_file():
        raise StrictContractError(f"receptor file not found: {path.name}")

    if root_dir is None:
        relative_path = path.name
    else:
        root = Path(root_dir).resolve()
        resolved = path.resolve()
        if not resolved.is_relative_to(root):
            raise StrictContractError(
                f"receptor {path.name} is outside the profile root"
            )
        relative_path = resolved.relative_to(root).as_posix()

    validate_relative_path(relative_path, "profile.receptor_relative_path")
    return relative_path, sha256_file(path), path.stat().st_size


def init_target_profile(
    *,
    receptor_path: str | Path,
    receptor_id: str,
    target_id: str | None = None,
    root_dir: str | Path | None = None,
    pocket_metadata: Mapping[str, Any] | None = None,
    grid_metadata: Mapping[str, Any] | None = None,
    proximity_only_observations: Iterable[str] = (),
) -> dict[str, Any]:
    """Start a target profile from a receptor file plus caller-held metadata.

    ``receptor_sha256`` and ``receptor_size_bytes`` are read off the file.
    ``pocket_metadata`` and ``grid_metadata`` are recorded verbatim and are
    rejected if they carry one of the five human-input judgements. The five
    are listed in ``human_input_required`` rather than guessed.

    ``target_id`` is a caller-held fact. Omitting it records ``None``; it is
    never derived from the receptor filename or from any other data at hand.
    """
    relative_path, digest, size_bytes = _receptor_facts(receptor_path, root_dir)

    pocket = (
        {}
        if pocket_metadata is None
        else _reject_forbidden_keys(
            _require_mapping(pocket_metadata, "pocket_metadata"), "pocket_metadata"
        )
    )
    grid = (
        {}
        if grid_metadata is None
        else _reject_forbidden_keys(
            _require_mapping(grid_metadata, "grid_metadata"), "grid_metadata"
        )
    )

    profile = {
        "profile_schema_version": PROFILE_SCHEMA_VERSION,
        "target_id": _require_optional_target_id(target_id),
        "receptor_id": _require_nonempty_string(receptor_id, "profile.receptor_id"),
        "receptor_sha256": digest,
        "receptor_relative_path": relative_path,
        "receptor_size_bytes": size_bytes,
        "pocket": pocket,
        "grid": grid,
        "interaction": {
            "classes_status": CLASSES_STATUS_NON_CONCLUSIVE,
            "enabled_classes": [],
            "proximity_only_observations": _require_string_list(
                list(proximity_only_observations),
                "profile.interaction.proximity_only_observations",
            ),
        },
        "human_input_required": list(HUMAN_INPUT_FIELDS),
    }
    return validate_target_profile(profile)


def validate_target_profile(data: object) -> dict[str, Any]:
    """Gate a target profile document, whoever wrote it."""
    values = _require_mapping(data, "target profile")
    unknown = sorted(str(key) for key in values if key not in PROFILE_FIELDS)
    if unknown:
        raise StrictContractError(
            f"target profile has unknown fields: {', '.join(unknown)}"
        )
    missing = sorted(field for field in PROFILE_FIELDS if field not in values)
    if missing:
        raise StrictContractError(
            f"target profile has missing fields: {', '.join(missing)}"
        )

    version = values["profile_schema_version"]
    if version != PROFILE_SCHEMA_VERSION:
        raise StrictContractError(
            f"unknown profile_schema_version {version!r}; this build implements "
            f"{PROFILE_SCHEMA_VERSION!r}"
        )

    _require_optional_target_id(values["target_id"])
    _require_nonempty_string(values["receptor_id"], "profile.receptor_id")
    _require_hex64(values["receptor_sha256"], "profile.receptor_sha256")
    validate_relative_path(
        values["receptor_relative_path"], "profile.receptor_relative_path"
    )
    size_bytes = values["receptor_size_bytes"]
    if isinstance(size_bytes, bool) or not isinstance(size_bytes, int):
        raise StrictContractError("profile.receptor_size_bytes must be an integer")
    if size_bytes < 0:
        raise StrictContractError("profile.receptor_size_bytes must not be negative")

    pocket = dict(_require_mapping(values["pocket"], "profile.pocket"))
    grid = dict(_require_mapping(values["grid"], "profile.grid"))
    _reject_forbidden_keys(pocket, "profile.pocket")
    _reject_forbidden_keys(grid, "profile.grid")

    interaction = _require_mapping(values["interaction"], "profile.interaction")
    unknown_interaction = sorted(
        str(key) for key in interaction if key not in INTERACTION_FIELDS
    )
    if unknown_interaction:
        raise StrictContractError(
            "profile.interaction has unknown fields: "
            f"{', '.join(unknown_interaction)}"
        )
    missing_interaction = sorted(
        field for field in INTERACTION_FIELDS if field not in interaction
    )
    if missing_interaction:
        raise StrictContractError(
            "profile.interaction has missing fields: "
            f"{', '.join(missing_interaction)}"
        )
    status = interaction["classes_status"]
    if status not in CLASSES_STATUS_VALUES:
        raise StrictContractError(
            "profile.interaction.classes_status must be one of: "
            f"{', '.join(CLASSES_STATUS_VALUES)}"
        )
    enabled_classes = _require_string_list(
        interaction["enabled_classes"], "profile.interaction.enabled_classes"
    )
    if PROXIMITY_ONLY_CLASS in enabled_classes:
        raise StrictContractError(
            f"{PROXIMITY_ONLY_CLASS!r} records a distance hit and cannot be "
            "promoted to a formal interaction class"
        )
    if status == CLASSES_STATUS_NON_CONCLUSIVE and enabled_classes:
        raise StrictContractError(
            "profile.interaction.enabled_classes must stay empty while "
            f"classes_status is {CLASSES_STATUS_NON_CONCLUSIVE!r}"
        )
    proximity = _require_string_list(
        interaction["proximity_only_observations"],
        "profile.interaction.proximity_only_observations",
    )

    human_input = _require_string_list(
        values["human_input_required"], "profile.human_input_required"
    )
    unknown_human_input = sorted(
        item for item in human_input if item not in HUMAN_INPUT_FIELDS
    )
    if unknown_human_input:
        raise StrictContractError(
            "profile.human_input_required has unknown fields: "
            f"{', '.join(unknown_human_input)}"
        )

    return {
        "profile_schema_version": PROFILE_SCHEMA_VERSION,
        "target_id": values["target_id"],
        "receptor_id": values["receptor_id"],
        "receptor_sha256": values["receptor_sha256"],
        "receptor_relative_path": values["receptor_relative_path"],
        "receptor_size_bytes": size_bytes,
        "pocket": pocket,
        "grid": grid,
        "interaction": {
            "classes_status": status,
            "enabled_classes": enabled_classes,
            "proximity_only_observations": proximity,
        },
        "human_input_required": human_input,
    }


def profile_needs_human_input(data: object) -> tuple[str, ...]:
    """Which of the five judgements the profile still does not carry."""
    profile = validate_target_profile(data)
    return tuple(
        field
        for field in HUMAN_INPUT_FIELDS
        if field in profile["human_input_required"]
    )


def write_target_profile(
    profile: Mapping[str, Any],
    profile_path: str | Path,
    *,
    root_dir: str | Path | None = None,
) -> ArtifactRef:
    """Write a validated profile and return its bundle artifact reference."""
    validated = validate_target_profile(profile)
    path = Path(profile_path)
    if path.is_symlink():
        raise StrictContractError(f"profile path must not be a symlink: {path.name}")

    payload = f"{canonical_json(validated)}\n".encode("utf-8")
    path.write_bytes(payload)

    root = (path.parent if root_dir is None else Path(root_dir)).resolve()
    resolved = path.resolve()
    if not resolved.is_relative_to(root):
        raise StrictContractError(
            f"profile document {path.name} is outside the bundle root"
        )
    relative_path = resolved.relative_to(root).as_posix()
    validate_relative_path(relative_path, "profile artifact relative_path")

    return ArtifactRef(
        kind=TARGET_PROFILE_ARTIFACT_KIND,
        relative_path=relative_path,
        sha256=sha256_file(path),
        size_bytes=len(payload),
        media_type=TARGET_PROFILE_MEDIA_TYPE,
        producer=TARGET_PROFILE_PRODUCER,
    )


def read_target_profile(profile_path: str | Path) -> dict[str, Any]:
    """Read and gate a profile document from disk."""
    path = Path(profile_path)
    if path.is_symlink():
        raise StrictContractError(f"profile path must not be a symlink: {path.name}")
    if not path.is_file():
        raise StrictContractError(f"profile document not found: {path.name}")
    return validate_target_profile(json.loads(path.read_text(encoding="utf-8")))


__all__ = [
    "CLASSES_STATUS_HUMAN_PROVIDED",
    "CLASSES_STATUS_NON_CONCLUSIVE",
    "CLASSES_STATUS_VALUES",
    "FORBIDDEN_METADATA_KEYS",
    "HUMAN_INPUT_FIELDS",
    "INTERACTION_FIELDS",
    "PROFILE_FIELDS",
    "PROFILE_SCHEMA_VERSION",
    "PROXIMITY_ONLY_CLASS",
    "TARGET_PROFILE_ARTIFACT_KIND",
    "TARGET_PROFILE_MEDIA_TYPE",
    "TARGET_PROFILE_PRODUCER",
    "init_target_profile",
    "profile_needs_human_input",
    "read_target_profile",
    "validate_target_profile",
    "write_target_profile",
]
