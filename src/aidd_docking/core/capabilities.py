"""EngineCapability: single canonical capability + maturity source (P1-03).

P1-03-R1 §4.4 merges TE2's dual maturity/capability snapshots into one
``EngineCapability``. ``installed`` / ``loadable`` / ``engine_available`` /
``validated`` / ``recommended`` are recorded separately; ``maturity`` is the
canonical projection of those booleans and contradictory declarations are
rejected (fail closed). There is deliberately no ``EngineMaturitySnapshot``
type and no parallel ``available`` wire field.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from typing import Any, Mapping

from aidd_docking.core.errors import StrictContractError


class EngineeringStatus(str, Enum):
    NOT_IMPLEMENTED = "engineering_not_implemented"
    IMPLEMENTED = "engineering_implemented"


class RealBackendStatus(str, Enum):
    NOT_ASSESSED = "real_backend_not_assessed"
    SMOKE_PASSED = "real_backend_smoke_passed"


class MethodValidationStatus(str, Enum):
    NOT_ASSESSED = "method_validation_not_assessed"
    PASSED = "method_validation_passed"
    FAILED = "method_validation_failed"


class MaturityLevel(str, Enum):
    UNAVAILABLE = "unavailable"
    EXPERIMENTAL = "experimental"
    VALIDATED = "validated"
    RECOMMENDED = "recommended"


ENGINEERING_STATUSES: tuple[str, ...] = tuple(s.value for s in EngineeringStatus)
REAL_BACKEND_STATUSES: tuple[str, ...] = tuple(s.value for s in RealBackendStatus)
METHOD_VALIDATION_STATUSES: tuple[str, ...] = tuple(
    s.value for s in MethodValidationStatus
)
MATURITY_LEVELS: tuple[str, ...] = tuple(s.value for s in MaturityLevel)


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


def _require_status(value: object, allowed: tuple[str, ...], field_name: str) -> str:
    if isinstance(value, Enum):
        value = value.value
    if not isinstance(value, str) or value not in allowed:
        raise StrictContractError(
            f"{field_name} must be one of: {', '.join(allowed)}"
        )
    return value


def _require_string_tuple(value: object, field_name: str) -> tuple[str, ...]:
    if isinstance(value, (list, tuple)):
        return tuple(
            _require_nonempty_string(item, f"{field_name}[]") for item in value
        )
    raise StrictContractError(f"{field_name} must be an array of strings")


def project_maturity(
    *, recommended: bool, validated: bool, engine_available: bool
) -> str:
    """Canonical maturity projection (P1-03-R1 §4.4)."""
    if recommended:
        return MaturityLevel.RECOMMENDED.value
    if validated:
        return MaturityLevel.VALIDATED.value
    if engine_available:
        return MaturityLevel.EXPERIMENTAL.value
    return MaturityLevel.UNAVAILABLE.value


@dataclass(frozen=True)
class EngineCapability:
    """Single-source capability record; illegal combinations fail closed."""

    engine_id: str
    api_version: str
    installed: bool
    loadable: bool
    engine_available: bool
    engineering_status: str
    real_backend_status: str
    method_validation_status: str
    validated: bool
    recommended: bool
    maturity: str
    supported_operations: tuple[str, ...]
    required_external_tools: tuple[str, ...]
    limitations: tuple[str, ...]

    def __post_init__(self) -> None:
        object.__setattr__(
            self,
            "engine_id",
            _plain(_require_nonempty_string(self.engine_id, "capability.engine_id")),
        )
        object.__setattr__(
            self,
            "api_version",
            _plain(
                _require_nonempty_string(self.api_version, "capability.api_version")
            ),
        )
        for name in ("installed", "loadable", "engine_available", "validated", "recommended"):
            _require_bool(getattr(self, name), f"capability.{name}")
        object.__setattr__(
            self,
            "engineering_status",
            _require_status(
                self.engineering_status,
                ENGINEERING_STATUSES,
                "capability.engineering_status",
            ),
        )
        object.__setattr__(
            self,
            "real_backend_status",
            _require_status(
                self.real_backend_status,
                REAL_BACKEND_STATUSES,
                "capability.real_backend_status",
            ),
        )
        object.__setattr__(
            self,
            "method_validation_status",
            _require_status(
                self.method_validation_status,
                METHOD_VALIDATION_STATUSES,
                "capability.method_validation_status",
            ),
        )
        object.__setattr__(
            self,
            "maturity",
            _require_status(self.maturity, MATURITY_LEVELS, "capability.maturity"),
        )
        object.__setattr__(
            self,
            "supported_operations",
            _require_string_tuple(
                self.supported_operations, "capability.supported_operations"
            ),
        )
        object.__setattr__(
            self,
            "required_external_tools",
            _require_string_tuple(
                self.required_external_tools, "capability.required_external_tools"
            ),
        )
        object.__setattr__(
            self,
            "limitations",
            _require_string_tuple(self.limitations, "capability.limitations"),
        )
        self._reject_illegal_combinations()
        projected = project_maturity(
            recommended=self.recommended,
            validated=self.validated,
            engine_available=self.engine_available,
        )
        if self.maturity != projected:
            raise StrictContractError(
                "capability.maturity must be the canonical projection "
                f"{projected!r}, got {self.maturity!r}"
            )

    def _reject_illegal_combinations(self) -> None:
        implemented = EngineeringStatus.IMPLEMENTED.value
        smoke_passed = RealBackendStatus.SMOKE_PASSED.value
        passed = MethodValidationStatus.PASSED.value
        failed = MethodValidationStatus.FAILED.value
        if self.loadable and not self.installed:
            raise StrictContractError(
                "capability: loadable=true requires installed=true"
            )
        if self.engine_available and not (self.installed and self.loadable):
            raise StrictContractError(
                "capability: engine_available=true requires installed and loadable"
            )
        if self.engine_available and self.engineering_status != implemented:
            raise StrictContractError(
                "capability: engine_available=true requires "
                "engineering_status=engineering_implemented"
            )
        if self.engine_available and self.real_backend_status != smoke_passed:
            raise StrictContractError(
                "capability: engine_available=true requires "
                "real_backend_status=real_backend_smoke_passed"
            )
        if self.real_backend_status == smoke_passed and self.engineering_status != implemented:
            raise StrictContractError(
                "capability: real_backend_smoke_passed requires "
                "engineering_status=engineering_implemented"
            )
        if self.validated and not self.engine_available:
            raise StrictContractError(
                "capability: validated=true requires engine_available=true"
            )
        if self.validated and self.method_validation_status != passed:
            raise StrictContractError(
                "capability: validated=true requires "
                "method_validation_status=method_validation_passed"
            )
        if self.method_validation_status == passed and not self.validated:
            raise StrictContractError(
                "capability: method_validation_passed requires validated=true"
            )
        if self.recommended and not self.validated:
            raise StrictContractError(
                "capability: recommended=true requires validated=true"
            )
        if self.method_validation_status == failed and self.validated:
            raise StrictContractError(
                "capability: method_validation_failed forbids validated=true"
            )
        if self.method_validation_status == failed and self.recommended:
            raise StrictContractError(
                "capability: method_validation_failed forbids recommended=true"
            )

    def to_dict(self) -> dict[str, Any]:
        return {
            "engine_id": self.engine_id,
            "api_version": self.api_version,
            "installed": self.installed,
            "loadable": self.loadable,
            "engine_available": self.engine_available,
            "engineering_status": self.engineering_status,
            "real_backend_status": self.real_backend_status,
            "method_validation_status": self.method_validation_status,
            "validated": self.validated,
            "recommended": self.recommended,
            "maturity": self.maturity,
            "supported_operations": list(self.supported_operations),
            "required_external_tools": list(self.required_external_tools),
            "limitations": list(self.limitations),
        }

    @classmethod
    def from_dict(cls, data: object) -> "EngineCapability":
        values = _require_mapping(data, "EngineCapability")
        expected = {
            "engine_id",
            "api_version",
            "installed",
            "loadable",
            "engine_available",
            "engineering_status",
            "real_backend_status",
            "method_validation_status",
            "validated",
            "recommended",
            "maturity",
            "supported_operations",
            "required_external_tools",
            "limitations",
        }
        unknown = sorted(str(key) for key in values if key not in expected)
        missing = sorted(expected - set(values))
        if unknown:
            raise StrictContractError(
                f"EngineCapability has unknown fields: {', '.join(unknown)}"
            )
        if missing:
            raise StrictContractError(
                f"EngineCapability has missing fields: {', '.join(missing)}"
            )
        return cls(
            engine_id=_require_nonempty_string(values["engine_id"], "capability.engine_id"),
            api_version=_require_nonempty_string(
                values["api_version"], "capability.api_version"
            ),
            installed=_require_bool(values["installed"], "capability.installed"),
            loadable=_require_bool(values["loadable"], "capability.loadable"),
            engine_available=_require_bool(
                values["engine_available"], "capability.engine_available"
            ),
            engineering_status=_require_status(
                values["engineering_status"],
                ENGINEERING_STATUSES,
                "capability.engineering_status",
            ),
            real_backend_status=_require_status(
                values["real_backend_status"],
                REAL_BACKEND_STATUSES,
                "capability.real_backend_status",
            ),
            method_validation_status=_require_status(
                values["method_validation_status"],
                METHOD_VALIDATION_STATUSES,
                "capability.method_validation_status",
            ),
            validated=_require_bool(values["validated"], "capability.validated"),
            recommended=_require_bool(values["recommended"], "capability.recommended"),
            maturity=_require_status(values["maturity"], MATURITY_LEVELS, "capability.maturity"),
            supported_operations=_require_string_tuple(
                values["supported_operations"], "capability.supported_operations"
            ),
            required_external_tools=_require_string_tuple(
                values["required_external_tools"], "capability.required_external_tools"
            ),
            limitations=_require_string_tuple(values["limitations"], "capability.limitations"),
        )


__all__ = [
    "ENGINEERING_STATUSES",
    "MATURITY_LEVELS",
    "METHOD_VALIDATION_STATUSES",
    "REAL_BACKEND_STATUSES",
    "EngineeringStatus",
    "EngineCapability",
    "MaturityLevel",
    "MethodValidationStatus",
    "RealBackendStatus",
    "project_maturity",
]
