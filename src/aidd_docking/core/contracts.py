"""Product-level job request and plan/dry-run/execute result shapes.

P1-03-R1 §4.2: this module is the single canonical home of the product-level
request. ``requested_engine`` only accepts concrete engine ids; ``auto``
selection lives exclusively in ``core.routing.RouteRequest``. Authorization,
capability and maturity fields are deliberately absent here.

Public schema id (tentative, round 1): ``aidd.docking.contract.v0``.
Legacy ids (te1-lite-v1 / te2-lite-v1) are not public API versions.
"""

import math
from dataclasses import dataclass
from enum import Enum
from typing import Any, Mapping

from aidd_docking.core.artifacts import ArtifactRef, validate_relative_path
from aidd_docking.core.errors import StrictContractError

SCHEMA_VERSION = "aidd.docking.contract.v0"


class EngineId(str, Enum):
    RIGID = "rigid"
    LOCAL_IFD = "local_ifd"
    IFD_MD = "ifd_md"


ENGINE_IDS: tuple[str, ...] = tuple(engine.value for engine in EngineId)


class Operation(str, Enum):
    PLAN = "plan"
    DRY_RUN = "dry_run"
    EXECUTE = "execute"


class PlanStatus(str, Enum):
    READY = "ready"
    BLOCKED = "blocked"


class ResultStatus(str, Enum):
    BLOCKED = "blocked"
    COMPLETED = "completed"
    COMPLETED_WITH_WARNINGS = "completed_with_warnings"
    FAILED = "failed"


def _plain(value: Any) -> Any:
    return value.value if isinstance(value, Enum) else value


def _require_mapping(data: object, label: str) -> Mapping[str, Any]:
    if not isinstance(data, Mapping):
        raise StrictContractError(f"{label} must be an object")
    return data


def _require_nonempty_string(value: object, field_name: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise StrictContractError(f"{field_name} must be a non-empty string")
    return value


def _require_bool(value: object, field_name: str) -> bool:
    if not isinstance(value, bool):
        raise StrictContractError(f"{field_name} must be a boolean")
    return value


def _require_int(value: object, field_name: str, *, minimum: int = 0) -> int:
    if isinstance(value, bool) or not isinstance(value, int) or value < minimum:
        raise StrictContractError(f"{field_name} must be an integer >= {minimum}")
    return value


def _require_schema_version(value: object) -> str:
    if value != SCHEMA_VERSION:
        raise StrictContractError(
            f"schema_version must be {SCHEMA_VERSION!r}, got {value!r}"
        )
    return SCHEMA_VERSION


def _require_engine_id(value: object, field_name: str) -> EngineId:
    if isinstance(value, EngineId):
        return value
    if isinstance(value, str):
        try:
            return EngineId(value)
        except ValueError as exc:
            raise StrictContractError(
                f"{field_name} must be one of: {', '.join(ENGINE_IDS)}"
            ) from exc
    raise StrictContractError(f"{field_name} must be one of: {', '.join(ENGINE_IDS)}")


def _require_optional_engine_id(value: object, field_name: str) -> EngineId | None:
    if value is None:
        return None
    return _require_engine_id(value, field_name)


def _require_enum_member(value: object, enum_type: type, field_name: str, label: str):
    if isinstance(value, enum_type):
        return value
    if isinstance(value, str):
        try:
            return enum_type(value)
        except ValueError as exc:
            raise StrictContractError(f"{field_name} must be {label}") from exc
    raise StrictContractError(f"{field_name} must be {label}")


def _require_tuple_of(value: object, item_type: type, field_name: str) -> tuple:
    if not isinstance(value, (list, tuple)):
        raise StrictContractError(f"{field_name} must be an array")
    return tuple(
        item
        if isinstance(item, item_type)
        else _raise_tuple_item(field_name, item_type)
        for item in value
    )


def _raise_tuple_item(field_name: str, item_type: type):
    raise StrictContractError(f"{field_name} items must be {item_type.__name__}")


def _require_exact_fields(
    values: Mapping[str, Any], label: str, fields: set[str]
) -> None:
    unknown = sorted(str(key) for key in values if key not in fields)
    missing = sorted(fields - set(values))
    if unknown:
        raise StrictContractError(f"{label} has unknown fields: {', '.join(unknown)}")
    if missing:
        raise StrictContractError(f"{label} has missing fields: {', '.join(missing)}")


@dataclass(frozen=True)
class WarningRecord:
    code: str
    message: str

    def __post_init__(self) -> None:
        _require_nonempty_string(self.code, "warning.code")
        _require_nonempty_string(self.message, "warning.message")

    def to_dict(self) -> dict[str, Any]:
        return {"code": self.code, "message": self.message}

    @classmethod
    def from_dict(cls, data: object) -> "WarningRecord":
        values = _require_mapping(data, "WarningRecord")
        _require_exact_fields(values, "WarningRecord", {"code", "message"})
        return cls(
            code=_require_nonempty_string(values["code"], "warning.code"),
            message=_require_nonempty_string(values["message"], "warning.message"),
        )


@dataclass(frozen=True)
class FailureRecord:
    code: str
    message: str

    def __post_init__(self) -> None:
        _require_nonempty_string(self.code, "failure.code")
        _require_nonempty_string(self.message, "failure.message")

    def to_dict(self) -> dict[str, Any]:
        return {"code": self.code, "message": self.message}

    @classmethod
    def from_dict(cls, data: object) -> "FailureRecord":
        values = _require_mapping(data, "FailureRecord")
        _require_exact_fields(values, "FailureRecord", {"code", "message"})
        return cls(
            code=_require_nonempty_string(values["code"], "failure.code"),
            message=_require_nonempty_string(values["message"], "failure.message"),
        )


@dataclass(frozen=True)
class DockingRequest:
    """Product-level job request (P1-03-R1 §4.2).

    Portable job identity per §4.2.4: required non-empty ``job_id``,
    optional ``project_id``, optional relative ``manifest_path`` (same
    rejection rules as ``ArtifactRef.relative_path``). No authorization,
    capability, or maturity fields; no ``auto`` selector.
    """

    case_id: str
    job_id: str
    requested_engine: EngineId
    project_id: str | None = None
    manifest_path: str | None = None
    schema_version: str = SCHEMA_VERSION

    def __post_init__(self) -> None:
        _require_nonempty_string(self.case_id, "request.case_id")
        _require_nonempty_string(self.job_id, "request.job_id")
        object.__setattr__(
            self,
            "requested_engine",
            _require_engine_id(self.requested_engine, "request.requested_engine"),
        )
        if self.project_id is not None:
            _require_nonempty_string(self.project_id, "request.project_id")
        if self.manifest_path is not None:
            validate_relative_path(self.manifest_path, "request.manifest_path")
        _require_schema_version(self.schema_version)

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": self.schema_version,
            "case_id": self.case_id,
            "job_id": self.job_id,
            "requested_engine": self.requested_engine.value,
            "project_id": self.project_id,
            "manifest_path": self.manifest_path,
        }

    @classmethod
    def from_dict(cls, data: object) -> "DockingRequest":
        values = _require_mapping(data, "DockingRequest")
        _require_exact_fields(
            values,
            "DockingRequest",
            {
                "schema_version",
                "case_id",
                "job_id",
                "requested_engine",
                "project_id",
                "manifest_path",
            },
        )
        return cls(
            case_id=_require_nonempty_string(values["case_id"], "request.case_id"),
            job_id=_require_nonempty_string(values["job_id"], "request.job_id"),
            requested_engine=_require_engine_id(
                values["requested_engine"], "request.requested_engine"
            ),
            project_id=(
                None
                if values["project_id"] is None
                else _require_nonempty_string(values["project_id"], "request.project_id")
            ),
            manifest_path=(
                None
                if values["manifest_path"] is None
                else validate_relative_path(
                    values["manifest_path"], "request.manifest_path"
                )
            ),
            schema_version=_require_schema_version(values["schema_version"]),
        )


def _validate_result_status(
    *,
    status: ResultStatus,
    warnings: tuple[WarningRecord, ...],
    failures: tuple[FailureRecord, ...],
    label: str,
) -> None:
    if status in {ResultStatus.BLOCKED, ResultStatus.FAILED} and not failures:
        raise StrictContractError(f"{label} status {status.value} requires failures")
    if status in {ResultStatus.COMPLETED, ResultStatus.COMPLETED_WITH_WARNINGS} and failures:
        raise StrictContractError(f"{label} status {status.value} forbids failures")
    if status is ResultStatus.COMPLETED and warnings:
        raise StrictContractError(f"{label} completed status forbids warnings")
    if status is ResultStatus.COMPLETED_WITH_WARNINGS and not warnings:
        raise StrictContractError(
            f"{label} completed_with_warnings requires warnings"
        )


@dataclass(frozen=True)
class PlanResult:
    """Wire shape for the plan stage (round 1: validation only)."""

    case_id: str
    job_id: str
    requested_engine: EngineId
    status: PlanStatus
    execution_allowed: bool
    expected_artifacts: tuple[ArtifactRef, ...] = ()
    warnings: tuple[WarningRecord, ...] = ()
    failures: tuple[FailureRecord, ...] = ()
    operation: Operation = Operation.PLAN
    schema_version: str = SCHEMA_VERSION

    def __post_init__(self) -> None:
        _require_nonempty_string(self.case_id, "plan.case_id")
        _require_nonempty_string(self.job_id, "plan.job_id")
        object.__setattr__(
            self,
            "requested_engine",
            _require_engine_id(self.requested_engine, "plan.requested_engine"),
        )
        object.__setattr__(
            self, "status", _require_enum_member(self.status, PlanStatus, "plan.status", "PlanStatus")
        )
        _require_bool(self.execution_allowed, "plan.execution_allowed")
        object.__setattr__(
            self,
            "operation",
            _require_enum_member(self.operation, Operation, "plan.operation", "Operation"),
        )
        if self.operation is not Operation.PLAN:
            raise StrictContractError("PlanResult operation must be plan")
        _require_schema_version(self.schema_version)
        object.__setattr__(
            self,
            "expected_artifacts",
            _require_tuple_of(self.expected_artifacts, ArtifactRef, "plan.expected_artifacts"),
        )
        object.__setattr__(
            self, "warnings", _require_tuple_of(self.warnings, WarningRecord, "plan.warnings")
        )
        object.__setattr__(
            self, "failures", _require_tuple_of(self.failures, FailureRecord, "plan.failures")
        )
        if self.status is PlanStatus.BLOCKED:
            if not self.failures:
                raise StrictContractError("blocked plan requires failures")
            if self.execution_allowed:
                raise StrictContractError("blocked plan cannot set execution_allowed")
        elif self.failures:
            raise StrictContractError("ready plan forbids failures")

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": self.schema_version,
            "case_id": self.case_id,
            "job_id": self.job_id,
            "requested_engine": self.requested_engine.value,
            "operation": self.operation.value,
            "status": self.status.value,
            "execution_allowed": self.execution_allowed,
            "expected_artifacts": [item.to_dict() for item in self.expected_artifacts],
            "warnings": [item.to_dict() for item in self.warnings],
            "failures": [item.to_dict() for item in self.failures],
        }

    @classmethod
    def from_dict(cls, data: object) -> "PlanResult":
        values = _require_mapping(data, "PlanResult")
        _require_exact_fields(
            values,
            "PlanResult",
            {
                "schema_version",
                "case_id",
                "job_id",
                "requested_engine",
                "operation",
                "status",
                "execution_allowed",
                "expected_artifacts",
                "warnings",
                "failures",
            },
        )
        return cls(
            case_id=_require_nonempty_string(values["case_id"], "plan.case_id"),
            job_id=_require_nonempty_string(values["job_id"], "plan.job_id"),
            requested_engine=_require_engine_id(
                values["requested_engine"], "plan.requested_engine"
            ),
            status=_require_enum_member(values["status"], PlanStatus, "plan.status", "PlanStatus"),
            execution_allowed=_require_bool(
                values["execution_allowed"], "plan.execution_allowed"
            ),
            expected_artifacts=tuple(
                ArtifactRef.from_dict(item) for item in _require_list(values["expected_artifacts"], "plan.expected_artifacts")
            ),
            warnings=tuple(
                WarningRecord.from_dict(item) for item in _require_list(values["warnings"], "plan.warnings")
            ),
            failures=tuple(
                FailureRecord.from_dict(item) for item in _require_list(values["failures"], "plan.failures")
            ),
            operation=_require_enum_member(
                values["operation"], Operation, "plan.operation", "Operation"
            ),
            schema_version=_require_schema_version(values["schema_version"]),
        )


def _require_list(value: object, field_name: str) -> list:
    if not isinstance(value, list):
        raise StrictContractError(f"{field_name} must be an array")
    return value

def _require_exact_fields_with_optional(
    values: Mapping[str, Any],
    label: str,
    *,
    required: set[str],
    optional: set[str],
) -> None:
    """Exact-fields check where ``optional`` keys may be omitted or null."""
    allowed = required | optional
    unknown = sorted(str(key) for key in values if key not in allowed)
    missing = sorted(required - set(values))
    if unknown:
        raise StrictContractError(f"{label} has unknown fields: {', '.join(unknown)}")
    if missing:
        raise StrictContractError(f"{label} has missing fields: {', '.join(missing)}")


def _parse_optional_list(values: Mapping[str, Any], field_name: str) -> list:
    """Wire keys where omitted ≡ null ≡ empty (OSS-RIGID-2 §12.4)."""
    raw = values.get(field_name)
    if raw is None:
        return []
    if not isinstance(raw, list):
        raise StrictContractError(f"execution.{field_name} must be an array")
    return raw


@dataclass(frozen=True)
class DryRunResult:
    """Wire shape for the dry-run stage (round 1: validation only)."""

    case_id: str
    job_id: str
    requested_engine: EngineId
    status: ResultStatus
    expected_artifacts: tuple[ArtifactRef, ...] = ()
    warnings: tuple[WarningRecord, ...] = ()
    failures: tuple[FailureRecord, ...] = ()
    operation: Operation = Operation.DRY_RUN
    schema_version: str = SCHEMA_VERSION

    def __post_init__(self) -> None:
        _require_nonempty_string(self.case_id, "dry_run.case_id")
        _require_nonempty_string(self.job_id, "dry_run.job_id")
        object.__setattr__(
            self,
            "requested_engine",
            _require_engine_id(self.requested_engine, "dry_run.requested_engine"),
        )
        object.__setattr__(
            self,
            "status",
            _require_enum_member(self.status, ResultStatus, "dry_run.status", "ResultStatus"),
        )
        object.__setattr__(
            self,
            "operation",
            _require_enum_member(self.operation, Operation, "dry_run.operation", "Operation"),
        )
        if self.operation is not Operation.DRY_RUN:
            raise StrictContractError("DryRunResult operation must be dry_run")
        _require_schema_version(self.schema_version)
        object.__setattr__(
            self,
            "expected_artifacts",
            _require_tuple_of(self.expected_artifacts, ArtifactRef, "dry_run.expected_artifacts"),
        )
        object.__setattr__(
            self, "warnings", _require_tuple_of(self.warnings, WarningRecord, "dry_run.warnings")
        )
        object.__setattr__(
            self, "failures", _require_tuple_of(self.failures, FailureRecord, "dry_run.failures")
        )
        _validate_result_status(
            status=self.status,
            warnings=self.warnings,
            failures=self.failures,
            label="dry-run",
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": self.schema_version,
            "case_id": self.case_id,
            "job_id": self.job_id,
            "requested_engine": self.requested_engine.value,
            "operation": self.operation.value,
            "status": self.status.value,
            "expected_artifacts": [item.to_dict() for item in self.expected_artifacts],
            "warnings": [item.to_dict() for item in self.warnings],
            "failures": [item.to_dict() for item in self.failures],
        }

    @classmethod
    def from_dict(cls, data: object) -> "DryRunResult":
        values = _require_mapping(data, "DryRunResult")
        _require_exact_fields(
            values,
            "DryRunResult",
            {
                "schema_version",
                "case_id",
                "job_id",
                "requested_engine",
                "operation",
                "status",
                "expected_artifacts",
                "warnings",
                "failures",
            },
        )
        return cls(
            case_id=_require_nonempty_string(values["case_id"], "dry_run.case_id"),
            job_id=_require_nonempty_string(values["job_id"], "dry_run.job_id"),
            requested_engine=_require_engine_id(
                values["requested_engine"], "dry_run.requested_engine"
            ),
            status=_require_enum_member(
                values["status"], ResultStatus, "dry_run.status", "ResultStatus"
            ),
            expected_artifacts=tuple(
                ArtifactRef.from_dict(item)
                for item in _require_list(values["expected_artifacts"], "dry_run.expected_artifacts")
            ),
            warnings=tuple(
                WarningRecord.from_dict(item)
                for item in _require_list(values["warnings"], "dry_run.warnings")
            ),
            failures=tuple(
                FailureRecord.from_dict(item)
                for item in _require_list(values["failures"], "dry_run.failures")
            ),
            operation=_require_enum_member(
                values["operation"], Operation, "dry_run.operation", "Operation"
            ),
            schema_version=_require_schema_version(values["schema_version"]),
        )


@dataclass(frozen=True)
class ScoreRecord:
    """One named docking score bound to a unit (OSS-RIGID-2 §12.4)."""

    name: str
    value: float
    unit: str

    def __post_init__(self) -> None:
        _require_nonempty_string(self.name, "score.name")
        if isinstance(self.value, bool) or not isinstance(self.value, (int, float)):
            raise StrictContractError("score.value must be a finite number")
        numeric = float(self.value)
        if not math.isfinite(numeric):
            raise StrictContractError("score.value must be a finite number")
        object.__setattr__(self, "value", numeric)
        _require_nonempty_string(self.unit, "score.unit")

    def to_dict(self) -> dict[str, Any]:
        return {"name": self.name, "value": self.value, "unit": self.unit}

    @classmethod
    def from_dict(cls, data: object) -> "ScoreRecord":
        values = _require_mapping(data, "ScoreRecord")
        _require_exact_fields(values, "ScoreRecord", {"name", "value", "unit"})
        return cls(
            name=_require_nonempty_string(values["name"], "score.name"),
            value=values["value"],
            unit=_require_nonempty_string(values["unit"], "score.unit"),
        )


_FORBIDDEN_EXTENSION_NAMESPACES: tuple[str, ...] = ("te1-lite-v1", "te2-lite-v1")


@dataclass(frozen=True)
class ExtensionRecord:
    """Namespaced extension payload (OSS-RIGID-2 §12.4).

    Namespaces are portable identifiers; the legacy TE schema ids never
    appear as namespaces on the public wire.
    """

    namespace: str
    data: Mapping[str, str]

    def __post_init__(self) -> None:
        namespace = _require_nonempty_string(self.namespace, "extension.namespace")
        if namespace in _FORBIDDEN_EXTENSION_NAMESPACES:
            raise StrictContractError(
                "extension.namespace must not reuse a legacy schema id"
            )
        if not isinstance(self.data, Mapping):
            raise StrictContractError("extension.data must be an object")
        object.__setattr__(self, "data", dict(self.data))
        for key, value in self.data.items():
            _require_nonempty_string(key, "extension.data key")
            _require_nonempty_string(value, f"extension.data[{key}]")

    def to_dict(self) -> dict[str, Any]:
        return {"namespace": self.namespace, "data": dict(self.data)}

    @classmethod
    def from_dict(cls, data: object) -> "ExtensionRecord":
        values = _require_mapping(data, "ExtensionRecord")
        _require_exact_fields(values, "ExtensionRecord", {"namespace", "data"})
        payload = values["data"]
        if not isinstance(payload, Mapping):
            raise StrictContractError("extension.data must be an object")
        return cls(namespace=values["namespace"], data=dict(payload))


_PROVENANCE_SEED_POLICIES: tuple[str, ...] = ("frozen", "variance")
_PROVENANCE_MODES: tuple[str, ...] = ("docking", "redocking")
_HEX64_CHARS = frozenset("0123456789abcdef")


def _require_hex64(value: object, field_name: str) -> str:
    if (
        not isinstance(value, str)
        or len(value) != 64
        or any(char not in _HEX64_CHARS for char in value)
    ):
        raise StrictContractError(
            f"{field_name} must be a 64-character lowercase hex digest"
        )
    return value


@dataclass(frozen=True)
class ExecutionProvenance:
    """Source-tracking record binding an execution to verifiable inputs.

    ``backend_binary_sha256`` is reserved for real executions; synthetic runs
    and runner-less engines must leave it ``None`` (never a fabricated
    digest). The ``argv_sha256`` binds the flags-only argv tuple (UTF-8 JSON
    array digest); raw command paths stay off the wire.
    """

    engine_id: str
    engine_api_version: str
    backend_id: str
    backend_version: str
    seed: int
    seed_source: str
    seed_policy: str
    mode: str
    argv_sha256: str
    config: ArtifactRef
    receptor: ArtifactRef
    ligand: ArtifactRef
    backend_binary_sha256: str | None = None

    def __post_init__(self) -> None:
        for name in (
            "engine_id",
            "engine_api_version",
            "backend_id",
            "backend_version",
            "seed_source",
        ):
            _require_nonempty_string(getattr(self, name), f"provenance.{name}")
        _require_int(self.seed, "provenance.seed", minimum=1)
        if self.seed_policy not in _PROVENANCE_SEED_POLICIES:
            raise StrictContractError(
                "provenance.seed_policy must be one of: "
                f"{', '.join(_PROVENANCE_SEED_POLICIES)}"
            )
        if self.mode not in _PROVENANCE_MODES:
            raise StrictContractError(
                f"provenance.mode must be one of: {', '.join(_PROVENANCE_MODES)}"
            )
        _require_hex64(self.argv_sha256, "provenance.argv_sha256")
        for name in ("config", "receptor", "ligand"):
            if not isinstance(getattr(self, name), ArtifactRef):
                raise StrictContractError(f"provenance.{name} must be an ArtifactRef")
        if self.backend_binary_sha256 is not None:
            _require_hex64(
                self.backend_binary_sha256, "provenance.backend_binary_sha256"
            )

    def to_dict(self) -> dict[str, Any]:
        return {
            "engine_id": self.engine_id,
            "engine_api_version": self.engine_api_version,
            "backend_id": self.backend_id,
            "backend_version": self.backend_version,
            "seed": self.seed,
            "seed_source": self.seed_source,
            "seed_policy": self.seed_policy,
            "mode": self.mode,
            "argv_sha256": self.argv_sha256,
            "config": self.config.to_dict(),
            "receptor": self.receptor.to_dict(),
            "ligand": self.ligand.to_dict(),
            "backend_binary_sha256": self.backend_binary_sha256,
        }

    @classmethod
    def from_dict(cls, data: object) -> "ExecutionProvenance":
        values = _require_mapping(data, "ExecutionProvenance")
        _require_exact_fields(values, "ExecutionProvenance", set(cls.__dataclass_fields__))
        binary = values["backend_binary_sha256"]
        return cls(
            engine_id=_require_nonempty_string(values["engine_id"], "provenance.engine_id"),
            engine_api_version=_require_nonempty_string(
                values["engine_api_version"], "provenance.engine_api_version"
            ),
            backend_id=_require_nonempty_string(values["backend_id"], "provenance.backend_id"),
            backend_version=_require_nonempty_string(
                values["backend_version"], "provenance.backend_version"
            ),
            seed=_require_int(values["seed"], "provenance.seed", minimum=1),
            seed_source=_require_nonempty_string(values["seed_source"], "provenance.seed_source"),
            seed_policy=_require_nonempty_string(values["seed_policy"], "provenance.seed_policy"),
            mode=_require_nonempty_string(values["mode"], "provenance.mode"),
            argv_sha256=_require_hex64(values["argv_sha256"], "provenance.argv_sha256"),
            config=ArtifactRef.from_dict(values["config"]),
            receptor=ArtifactRef.from_dict(values["receptor"]),
            ligand=ArtifactRef.from_dict(values["ligand"]),
            backend_binary_sha256=(
                None
                if binary is None
                else _require_hex64(binary, "provenance.backend_binary_sha256")
            ),
        )


@dataclass(frozen=True)
class ExecutionResult:
    """Wire shape for the execute stage.

    OSS-RIGID-2 adds source-tracking fields: ``scores`` / ``provenance`` /
    ``extensions``. On the wire the three keys are always emitted; on
    ``from_dict`` an omitted key, an explicit ``null`` and the empty default
    are all equivalent (same rule as ``ArtifactRef.schema_id``). Legacy TE
    empty-string provenance conventions stay off the public wire.
    """

    case_id: str
    job_id: str
    requested_engine: EngineId
    selected_engine: EngineId | None
    status: ResultStatus
    artifacts: tuple[ArtifactRef, ...] = ()
    pose_count: int = 0
    warnings: tuple[WarningRecord, ...] = ()
    failures: tuple[FailureRecord, ...] = ()
    operation: Operation = Operation.EXECUTE
    schema_version: str = SCHEMA_VERSION
    scores: tuple[ScoreRecord, ...] = ()
    provenance: ExecutionProvenance | None = None
    extensions: tuple[ExtensionRecord, ...] = ()
    def __post_init__(self) -> None:
        _require_nonempty_string(self.case_id, "execution.case_id")
        _require_nonempty_string(self.job_id, "execution.job_id")
        object.__setattr__(
            self,
            "requested_engine",
            _require_engine_id(self.requested_engine, "execution.requested_engine"),
        )
        object.__setattr__(
            self,
            "selected_engine",
            _require_optional_engine_id(self.selected_engine, "execution.selected_engine"),
        )
        object.__setattr__(
            self,
            "status",
            _require_enum_member(
                self.status, ResultStatus, "execution.status", "ResultStatus"
            ),
        )
        object.__setattr__(
            self,
            "operation",
            _require_enum_member(
                self.operation, Operation, "execution.operation", "Operation"
            ),
        )
        if self.operation is not Operation.EXECUTE:
            raise StrictContractError("ExecutionResult operation must be execute")
        _require_schema_version(self.schema_version)
        _require_int(self.pose_count, "execution.pose_count")
        object.__setattr__(
            self, "artifacts", _require_tuple_of(self.artifacts, ArtifactRef, "execution.artifacts")
        )
        object.__setattr__(
            self, "warnings", _require_tuple_of(self.warnings, WarningRecord, "execution.warnings")
        )
        object.__setattr__(
            self, "failures", _require_tuple_of(self.failures, FailureRecord, "execution.failures")
        )
        object.__setattr__(
            self, "scores", _require_tuple_of(self.scores, ScoreRecord, "execution.scores")
        )
        if self.provenance is not None and not isinstance(self.provenance, ExecutionProvenance):
            raise StrictContractError(
                "execution.provenance must be an ExecutionProvenance"
            )
        object.__setattr__(
            self,
            "extensions",
            _require_tuple_of(self.extensions, ExtensionRecord, "execution.extensions"),
        )
        _validate_result_status(
            status=self.status,
            warnings=self.warnings,
            failures=self.failures,
            label="execution",
        )
        if self.status is ResultStatus.BLOCKED and (
            self.artifacts or self.pose_count or self.scores
        ):
            raise StrictContractError("blocked execution cannot claim outputs")
        if self.status in {ResultStatus.COMPLETED, ResultStatus.COMPLETED_WITH_WARNINGS}:
            if not self.artifacts or self.pose_count < 1:
                raise StrictContractError(
                    "completed execution requires artifacts and pose_count >= 1"
                )
            if self.selected_engine is None:
                raise StrictContractError(
                    "completed execution requires selected_engine"
                )

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema_version": self.schema_version,
            "case_id": self.case_id,
            "job_id": self.job_id,
            "requested_engine": self.requested_engine.value,
            "selected_engine": (
                None if self.selected_engine is None else self.selected_engine.value
            ),
            "operation": self.operation.value,
            "status": self.status.value,
            "artifacts": [item.to_dict() for item in self.artifacts],
            "pose_count": self.pose_count,
            "warnings": [item.to_dict() for item in self.warnings],
            "failures": [item.to_dict() for item in self.failures],
            "scores": [item.to_dict() for item in self.scores],
            "provenance": (
                None if self.provenance is None else self.provenance.to_dict()
            ),
            "extensions": [item.to_dict() for item in self.extensions],
        }

    @classmethod
    def from_dict(cls, data: object) -> "ExecutionResult":
        values = _require_mapping(data, "ExecutionResult")
        _require_exact_fields_with_optional(
            values,
            "ExecutionResult",
            required={
                "schema_version",
                "case_id",
                "job_id",
                "requested_engine",
                "selected_engine",
                "operation",
                "status",
                "artifacts",
                "pose_count",
                "warnings",
                "failures",
            },
            optional={"scores", "provenance", "extensions"},
        )
        return cls(
            case_id=_require_nonempty_string(values["case_id"], "execution.case_id"),
            job_id=_require_nonempty_string(values["job_id"], "execution.job_id"),
            requested_engine=_require_engine_id(
                values["requested_engine"], "execution.requested_engine"
            ),
            selected_engine=_require_optional_engine_id(
                values["selected_engine"], "execution.selected_engine"
            ),
            status=_require_enum_member(
                values["status"], ResultStatus, "execution.status", "ResultStatus"
            ),
            artifacts=tuple(
                ArtifactRef.from_dict(item)
                for item in _require_list(values["artifacts"], "execution.artifacts")
            ),
            pose_count=_require_int(values["pose_count"], "execution.pose_count"),
            warnings=tuple(
                WarningRecord.from_dict(item)
                for item in _require_list(values["warnings"], "execution.warnings")
            ),
            failures=tuple(
                FailureRecord.from_dict(item)
                for item in _require_list(values["failures"], "execution.failures")
            ),
            operation=_require_enum_member(
                values["operation"], Operation, "execution.operation", "Operation"
            ),
            schema_version=_require_schema_version(values["schema_version"]),
            scores=tuple(
                ScoreRecord.from_dict(item)
                for item in _parse_optional_list(values, "scores")
            ),
            provenance=(
                None
                if values.get("provenance") is None
                else ExecutionProvenance.from_dict(values["provenance"])
            ),
            extensions=tuple(
                ExtensionRecord.from_dict(item)
                for item in _parse_optional_list(values, "extensions")
            ),
        )


__all__ = [
    "ENGINE_IDS",
    "SCHEMA_VERSION",
    "DockingRequest",
    "DryRunResult",
    "EngineId",
    "ExecutionProvenance",
    "ExecutionResult",
    "ExtensionRecord",
    "FailureRecord",
    "Operation",
    "PlanResult",
    "PlanStatus",
    "ResultStatus",
    "ScoreRecord",
    "WarningRecord",
]
