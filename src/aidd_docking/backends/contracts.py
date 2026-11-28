"""Backend-layer wire types: BackendJob / BackendCommand / BackendResult.

PLANNER decision ``R2-CONTRACTS-LOCATION-R1`` (working decision, not frozen):
these three types live here and nowhere else — not in ``backends/base.py``,
not in ``core/contracts.py``, not in ``vina.py``. They are backend-layer
wire, not product-layer request/result shapes.

Rules enforced here:
- every path field is a relative posix path (absolute paths, drive letters,
  backslashes, ``..`` and empty strings are rejected);
- ``BackendCommand.argv`` carries flags only: the first element must start
  with ``--`` and no executable name may enter the wire;
- ``BackendResult.parse_status`` uses the legacy parser's closed value set;
  a failed parse is never shaped like a successful completion.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Mapping

from aidd_docking.core.artifacts import ArtifactRef, validate_relative_path

SEED_POLICY_FROZEN = "frozen"
SEED_POLICY_VARIANCE = "variance"
SEED_POLICIES: tuple[str, ...] = (SEED_POLICY_FROZEN, SEED_POLICY_VARIANCE)

PARSE_STATUS_PARSED = "parsed"
PARSE_STATUS_PARSED_WITH_WARNINGS = "parsed_with_warnings"
PARSE_STATUS_FAILED = "parse_failed"
PARSE_STATUSES: tuple[str, ...] = (
    PARSE_STATUS_PARSED,
    PARSE_STATUS_PARSED_WITH_WARNINGS,
    PARSE_STATUS_FAILED,
)


def _require_mapping(data: object, label: str) -> Mapping[str, Any]:
    if not isinstance(data, Mapping):
        raise ValueError(f"{label} must be an object")
    return data


def _require_exact_fields(
    values: Mapping[str, Any], label: str, fields: set[str]
) -> None:
    unknown = sorted(str(key) for key in values if key not in fields)
    missing = sorted(fields - set(values))
    if unknown:
        raise ValueError(f"{label} has unknown fields: {', '.join(unknown)}")
    if missing:
        raise ValueError(f"{label} has missing fields: {', '.join(missing)}")


def _require_nonempty_string(value: object, field_name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{field_name} must be a non-empty string")
    return value


def _require_int(value: object, field_name: str, *, minimum: int = 1) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value < minimum:
        raise ValueError(f"{field_name} must be an integer >= {minimum}")
    return value


def _require_bool(value: object, field_name: str) -> bool:
    if not isinstance(value, bool):
        raise ValueError(f"{field_name} must be a boolean")
    return value


def _require_relpath(value: object, field_name: str) -> str:
    if not isinstance(value, str):
        raise ValueError(f"{field_name} must be a relative posix path string")
    return validate_relative_path(value, field_name)


@dataclass(frozen=True)
class BackendJob:
    """One docking job for a backend adapter (backend-layer wire).

    Coordinates and box dims are strings on purpose (aligned with the legacy
    ``EngineJob`` so numeric formatting never drifts silently). ``seed`` stays
    optional at the wire level so the frozen-seed gate can reject a missing
    seed with its own message instead of a construction error.
    """

    job_id: str
    receptor_pdbqt: str
    ligand_pdbqt: str
    center_x: str
    center_y: str
    center_z: str
    box_x: str
    box_y: str
    box_z: str
    output_dir: str
    exhaustiveness: int = 16
    num_modes: int = 20
    cpu: int = 1
    seed: int | None = None
    seed_source: str = ""
    seed_policy: str = SEED_POLICY_FROZEN

    def __post_init__(self) -> None:
        _require_nonempty_string(self.job_id, "job.job_id")
        _require_relpath(self.receptor_pdbqt, "job.receptor_pdbqt")
        _require_relpath(self.ligand_pdbqt, "job.ligand_pdbqt")
        for name in ("center_x", "center_y", "center_z", "box_x", "box_y", "box_z"):
            _require_nonempty_string(getattr(self, name), f"job.{name}")
        _require_relpath(self.output_dir, "job.output_dir")
        _require_int(self.exhaustiveness, "job.exhaustiveness")
        _require_int(self.num_modes, "job.num_modes")
        _require_int(self.cpu, "job.cpu")
        if self.seed is not None:
            _require_int(self.seed, "job.seed", minimum=1)
        _require_nonempty_string(self.seed_source, "job.seed_source")
        if self.seed_policy not in SEED_POLICIES:
            raise ValueError(
                f"job.seed_policy must be one of: {', '.join(SEED_POLICIES)}"
            )

    def to_dict(self) -> dict[str, Any]:
        return {
            "job_id": self.job_id,
            "receptor_pdbqt": self.receptor_pdbqt,
            "ligand_pdbqt": self.ligand_pdbqt,
            "center_x": self.center_x,
            "center_y": self.center_y,
            "center_z": self.center_z,
            "box_x": self.box_x,
            "box_y": self.box_y,
            "box_z": self.box_z,
            "output_dir": self.output_dir,
            "exhaustiveness": self.exhaustiveness,
            "num_modes": self.num_modes,
            "cpu": self.cpu,
            "seed": self.seed,
            "seed_source": self.seed_source,
            "seed_policy": self.seed_policy,
        }

    @classmethod
    def from_dict(cls, data: object) -> "BackendJob":
        values = _require_mapping(data, "BackendJob")
        _require_exact_fields(values, "BackendJob", set(cls.__dataclass_fields__))
        return cls(
            job_id=_require_nonempty_string(values["job_id"], "job.job_id"),
            receptor_pdbqt=_require_relpath(values["receptor_pdbqt"], "job.receptor_pdbqt"),
            ligand_pdbqt=_require_relpath(values["ligand_pdbqt"], "job.ligand_pdbqt"),
            center_x=_require_nonempty_string(values["center_x"], "job.center_x"),
            center_y=_require_nonempty_string(values["center_y"], "job.center_y"),
            center_z=_require_nonempty_string(values["center_z"], "job.center_z"),
            box_x=_require_nonempty_string(values["box_x"], "job.box_x"),
            box_y=_require_nonempty_string(values["box_y"], "job.box_y"),
            box_z=_require_nonempty_string(values["box_z"], "job.box_z"),
            output_dir=_require_relpath(values["output_dir"], "job.output_dir"),
            exhaustiveness=_require_int(values["exhaustiveness"], "job.exhaustiveness"),
            num_modes=_require_int(values["num_modes"], "job.num_modes"),
            cpu=_require_int(values["cpu"], "job.cpu"),
            seed=(
                None
                if values["seed"] is None
                else _require_int(values["seed"], "job.seed", minimum=1)
            ),
            seed_source=_require_nonempty_string(values["seed_source"], "job.seed_source"),
            seed_policy=_require_nonempty_string(values["seed_policy"], "job.seed_policy"),
        )


@dataclass(frozen=True)
class BackendCommand:
    """Flags-only command shape; the executable never enters the wire."""

    config: ArtifactRef
    log_path: str
    out_pdbqt_path: str
    report_path: str
    argv: tuple[str, ...]
    dry_run: bool

    def __post_init__(self) -> None:
        if not isinstance(self.config, ArtifactRef):
            raise ValueError("command.config must be an ArtifactRef")
        _require_relpath(self.log_path, "command.log_path")
        _require_relpath(self.out_pdbqt_path, "command.out_pdbqt_path")
        _require_relpath(self.report_path, "command.report_path")
        if not isinstance(self.argv, (list, tuple)) or not self.argv:
            raise ValueError("command.argv must be a non-empty sequence of flags")
        for item in self.argv:
            _require_nonempty_string(item, "command.argv[]")
        argv = tuple(self.argv)
        if not argv[0].startswith("--"):
            raise ValueError(
                "command.argv must start with a flag; the executable is "
                "injected by the runner and never carried on the wire"
            )
        object.__setattr__(self, "argv", argv)
        _require_bool(self.dry_run, "command.dry_run")

    def to_dict(self) -> dict[str, Any]:
        return {
            "config": self.config.to_dict(),
            "log_path": self.log_path,
            "out_pdbqt_path": self.out_pdbqt_path,
            "report_path": self.report_path,
            "argv": list(self.argv),
            "dry_run": self.dry_run,
        }

    @classmethod
    def from_dict(cls, data: object) -> "BackendCommand":
        values = _require_mapping(data, "BackendCommand")
        _require_exact_fields(values, "BackendCommand", set(cls.__dataclass_fields__))
        argv = values["argv"]
        if not isinstance(argv, list):
            raise ValueError("command.argv must be an array")
        return cls(
            config=ArtifactRef.from_dict(values["config"]),
            log_path=_require_relpath(values["log_path"], "command.log_path"),
            out_pdbqt_path=_require_relpath(
                values["out_pdbqt_path"], "command.out_pdbqt_path"
            ),
            report_path=_require_relpath(values["report_path"], "command.report_path"),
            argv=tuple(_require_nonempty_string(item, "command.argv[]") for item in argv),
            dry_run=_require_bool(values["dry_run"], "command.dry_run"),
        )

    def flag_value(self, flag: str) -> str:
        """Return the value following ``flag`` in argv, or an empty string."""
        for index, item in enumerate(self.argv):
            if item == flag and index + 1 < len(self.argv):
                return self.argv[index + 1]
        return ""


@dataclass(frozen=True)
class BackendResult:
    """Parse outcome at the backend layer (never product-layer semantics)."""

    report: ArtifactRef
    parse_status: str
    pose_count: int
    warnings: tuple[str, ...]

    def __post_init__(self) -> None:
        if not isinstance(self.report, ArtifactRef):
            raise ValueError("result.report must be an ArtifactRef")
        if self.parse_status not in PARSE_STATUSES:
            raise ValueError(
                f"result.parse_status must be one of: {', '.join(PARSE_STATUSES)}"
            )
        _require_int(self.pose_count, "result.pose_count", minimum=0)
        if isinstance(self.warnings, (list, tuple)):
            normalized = tuple(
                _require_nonempty_string(item, "result.warnings[]")
                for item in self.warnings
            )
        else:
            raise ValueError("result.warnings must be an array of strings")
        object.__setattr__(self, "warnings", normalized)

    def to_dict(self) -> dict[str, Any]:
        return {
            "report": self.report.to_dict(),
            "parse_status": self.parse_status,
            "pose_count": self.pose_count,
            "warnings": list(self.warnings),
        }

    @classmethod
    def from_dict(cls, data: object) -> "BackendResult":
        values = _require_mapping(data, "BackendResult")
        _require_exact_fields(values, "BackendResult", set(cls.__dataclass_fields__))
        warnings = values["warnings"]
        if not isinstance(warnings, list):
            raise ValueError("result.warnings must be an array")
        return cls(
            report=ArtifactRef.from_dict(values["report"]),
            parse_status=_require_nonempty_string(
                values["parse_status"], "result.parse_status"
            ),
            pose_count=_require_int(values["pose_count"], "result.pose_count", minimum=0),
            warnings=tuple(
                _require_nonempty_string(item, "result.warnings[]") for item in warnings
            ),
        )


__all__ = [
    "PARSE_STATUS_FAILED",
    "PARSE_STATUS_PARSED",
    "PARSE_STATUS_PARSED_WITH_WARNINGS",
    "PARSE_STATUSES",
    "SEED_POLICIES",
    "SEED_POLICY_FROZEN",
    "SEED_POLICY_VARIANCE",
    "BackendCommand",
    "BackendJob",
    "BackendResult",
]
