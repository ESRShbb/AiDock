"""Stable error codes and error types for the aidd_docking public package.

R-08: the code strings below are provisional-but-tracked, NOT frozen. Any
change to a code value must be recorded in
docs/oss_rigid_api_decision_record.md before it ships.
"""

from __future__ import annotations

from typing import Any, Mapping

ENGINE_NOT_INSTALLED = "ENGINE_NOT_INSTALLED"
PLUGIN_API_INCOMPATIBLE = "PLUGIN_API_INCOMPATIBLE"
PLUGIN_LOAD_FAILED = "PLUGIN_LOAD_FAILED"
DUPLICATE_ENGINE_ID = "DUPLICATE_ENGINE_ID"
ENGINE_DEPENDENCY_UNAVAILABLE = "ENGINE_DEPENDENCY_UNAVAILABLE"
EXECUTION_NOT_AUTHORIZED = "EXECUTION_NOT_AUTHORIZED"

STABLE_ERROR_CODES: tuple[str, ...] = (
    ENGINE_NOT_INSTALLED,
    PLUGIN_API_INCOMPATIBLE,
    PLUGIN_LOAD_FAILED,
    DUPLICATE_ENGINE_ID,
    ENGINE_DEPENDENCY_UNAVAILABLE,
    EXECUTION_NOT_AUTHORIZED,
)

# Provisional code for strict wire-contract violations (seventh code, tracked
# in docs/oss_rigid_api_decision_record.md; not one of the audit §5.4 six).
STRICT_CONTRACT_VIOLATION = "STRICT_CONTRACT_VIOLATION"


class DockingContractError(Exception):
    """Base class for errors carrying a stable provisional code."""

    def __init__(
        self,
        code: str,
        message: str,
        *,
        details: Mapping[str, Any] | None = None,
    ) -> None:
        super().__init__(message)
        self.code = code
        self.message = message
        self.details: dict[str, Any] = dict(details or {})

    def __str__(self) -> str:
        return self.message


class StrictContractError(DockingContractError, ValueError):
    """Strict wire-contract violation (also a ValueError for callers)."""

    def __init__(
        self,
        message: str,
        *,
        details: Mapping[str, Any] | None = None,
    ) -> None:
        super().__init__(STRICT_CONTRACT_VIOLATION, message, details=details)


class EngineNotInstalledError(DockingContractError):
    def __init__(
        self,
        message: str,
        *,
        details: Mapping[str, Any] | None = None,
    ) -> None:
        super().__init__(ENGINE_NOT_INSTALLED, message, details=details)


class PluginApiIncompatibleError(DockingContractError):
    def __init__(
        self,
        message: str,
        *,
        details: Mapping[str, Any] | None = None,
    ) -> None:
        super().__init__(PLUGIN_API_INCOMPATIBLE, message, details=details)


class PluginLoadFailedError(DockingContractError):
    def __init__(
        self,
        message: str,
        *,
        details: Mapping[str, Any] | None = None,
    ) -> None:
        super().__init__(PLUGIN_LOAD_FAILED, message, details=details)


class DuplicateEngineIdError(DockingContractError):
    def __init__(
        self,
        message: str,
        *,
        details: Mapping[str, Any] | None = None,
    ) -> None:
        super().__init__(DUPLICATE_ENGINE_ID, message, details=details)


class EngineDependencyUnavailableError(DockingContractError):
    def __init__(
        self,
        message: str,
        *,
        details: Mapping[str, Any] | None = None,
    ) -> None:
        super().__init__(ENGINE_DEPENDENCY_UNAVAILABLE, message, details=details)


class ExecutionNotAuthorizedError(DockingContractError):
    def __init__(
        self,
        message: str,
        *,
        details: Mapping[str, Any] | None = None,
    ) -> None:
        super().__init__(EXECUTION_NOT_AUTHORIZED, message, details=details)


__all__ = [
    "DUPLICATE_ENGINE_ID",
    "ENGINE_DEPENDENCY_UNAVAILABLE",
    "ENGINE_NOT_INSTALLED",
    "EXECUTION_NOT_AUTHORIZED",
    "PLUGIN_API_INCOMPATIBLE",
    "PLUGIN_LOAD_FAILED",
    "STABLE_ERROR_CODES",
    "STRICT_CONTRACT_VIOLATION",
    "DockingContractError",
    "DuplicateEngineIdError",
    "EngineDependencyUnavailableError",
    "EngineNotInstalledError",
    "ExecutionNotAuthorizedError",
    "PluginApiIncompatibleError",
    "PluginLoadFailedError",
    "StrictContractError",
]
