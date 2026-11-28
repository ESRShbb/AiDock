"""Pure routing contracts (round 1: plan_route returns a decision, no execute).

P1-03-R1 §4.2/§4.8: ``RouteRequest`` is the ONLY request type allowed to carry
``auto`` selection. ``plan_route`` is a pure function (no filesystem, no
spawn, no binary probe) that consumes ``AuthorizationPolicy`` and the
installed-capability set on ``RouteContext``; it never fabricates capability
advertisements for missing engines. Fail-closed mechanism chosen for round 1
(single mechanism, recorded in the decision record): an explicit request for
an uninstalled engine returns a blocked ``RouteDecision`` carrying
``error_code=ENGINE_NOT_INSTALLED``.
"""

from __future__ import annotations

from enum import Enum
from dataclasses import dataclass
from typing import Any, Mapping

from aidd_docking.core.authorization import AuthorizationPolicy
from aidd_docking.core.capabilities import EngineCapability
from aidd_docking.core.contracts import EngineId
from aidd_docking.core.errors import ENGINE_NOT_INSTALLED, StrictContractError

ENGINE_SELECTOR_AUTO = "auto"
ENGINE_SELECTOR_EXPLICIT = "explicit"
_ENGINE_SELECTORS: tuple[str, ...] = (ENGINE_SELECTOR_AUTO, ENGINE_SELECTOR_EXPLICIT)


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


def _require_engine_id(value: object, field_name: str) -> EngineId:
    if isinstance(value, EngineId):
        return value
    if isinstance(value, str):
        try:
            return EngineId(value)
        except ValueError as exc:
            raise StrictContractError(
                f"{field_name} must be one of: {', '.join(e.value for e in EngineId)}"
            ) from exc
    raise StrictContractError(
        f"{field_name} must be one of: {', '.join(e.value for e in EngineId)}"
    )


@dataclass(frozen=True)
class RouteRequest:
    """Route-selection request; the only request type that may select ``auto``."""

    engine_selector: str
    requested_engine: EngineId | str | None = None

    def __post_init__(self) -> None:
        selector = _plain(self.engine_selector)
        if not isinstance(selector, str) or selector not in _ENGINE_SELECTORS:
            raise StrictContractError(
                "request.engine_selector must be one of: "
                f"{', '.join(_ENGINE_SELECTORS)}"
            )
        object.__setattr__(self, "engine_selector", selector)
        if self.requested_engine is None:
            if selector == ENGINE_SELECTOR_EXPLICIT:
                raise StrictContractError(
                    "explicit route request requires requested_engine"
                )
            object.__setattr__(self, "requested_engine", None)
            return
        if selector == ENGINE_SELECTOR_AUTO:
            raise StrictContractError(
                "auto route request must not carry requested_engine"
            )
        engine = _require_engine_id(self.requested_engine, "request.requested_engine")
        object.__setattr__(self, "requested_engine", engine)

    def to_dict(self) -> dict[str, Any]:
        return {
            "engine_selector": self.engine_selector,
            "requested_engine": (
                None
                if self.requested_engine is None
                else EngineId(self.requested_engine).value
            ),
        }

    @classmethod
    def from_dict(cls, data: object) -> "RouteRequest":
        values = _require_mapping(data, "RouteRequest")
        expected = {"engine_selector", "requested_engine"}
        unknown = sorted(str(key) for key in values if key not in expected)
        missing = sorted(expected - set(values))
        if unknown:
            raise StrictContractError(
                f"RouteRequest has unknown fields: {', '.join(unknown)}"
            )
        if missing:
            raise StrictContractError(
                f"RouteRequest has missing fields: {', '.join(missing)}"
            )
        requested = values["requested_engine"]
        return cls(
            engine_selector=values["engine_selector"],
            requested_engine=None if requested is None else requested,
        )


@dataclass(frozen=True)
class RouteContext:
    """Routing context: canonical authorization policy + installed capabilities.

    Round 1 deliberately does NOT force TE2's three-engine snapshot contract
    (P1-03-R1 §4.8, marked for round-2 re-review): a missing engine simply
    means "not installed"; no fabricated capability advertisement is created.
    """

    authorization: AuthorizationPolicy
    capabilities: tuple[EngineCapability, ...] = ()

    def __post_init__(self) -> None:
        if not isinstance(self.authorization, AuthorizationPolicy):
            raise StrictContractError(
                "context.authorization must be an AuthorizationPolicy"
            )
        if not isinstance(self.capabilities, (list, tuple)):
            raise StrictContractError("context.capabilities must be an array")
        capabilities = tuple(self.capabilities)
        seen: set[str] = set()
        for capability in capabilities:
            if not isinstance(capability, EngineCapability):
                raise StrictContractError(
                    "context.capabilities items must be EngineCapability"
                )
            if capability.engine_id in seen:
                raise StrictContractError(
                    f"context.capabilities has duplicate engine_id: "
                    f"{capability.engine_id}"
                )
            seen.add(capability.engine_id)
        object.__setattr__(self, "capabilities", capabilities)

    def capability_for(self, engine_id: str) -> EngineCapability | None:
        for capability in self.capabilities:
            if capability.engine_id == engine_id:
                return capability
        return None

    def to_dict(self) -> dict[str, Any]:
        return {
            "authorization": self.authorization.to_dict(),
            "capabilities": [capability.to_dict() for capability in self.capabilities],
        }

    @classmethod
    def from_dict(cls, data: object) -> "RouteContext":
        values = _require_mapping(data, "RouteContext")
        expected = {"authorization", "capabilities"}
        unknown = sorted(str(key) for key in values if key not in expected)
        missing = sorted(expected - set(values))
        if unknown:
            raise StrictContractError(
                f"RouteContext has unknown fields: {', '.join(unknown)}"
            )
        if missing:
            raise StrictContractError(
                f"RouteContext has missing fields: {', '.join(missing)}"
            )
        capabilities = values["capabilities"]
        if not isinstance(capabilities, list):
            raise StrictContractError("context.capabilities must be an array")
        return cls(
            authorization=AuthorizationPolicy.from_dict(values["authorization"]),
            capabilities=tuple(EngineCapability.from_dict(item) for item in capabilities),
        )


@dataclass(frozen=True)
class RouteDecision:
    """Derived routing output; never a second authorization policy."""

    selected_engine: str | None
    execution_allowed: bool
    error_code: str | None = None

    def __post_init__(self) -> None:
        _require_bool(self.execution_allowed, "decision.execution_allowed")
        if self.error_code is not None:
            _require_nonempty_string(self.error_code, "decision.error_code")
            if self.selected_engine is not None:
                raise StrictContractError(
                    "blocked decision must not select an engine"
                )
            if self.execution_allowed:
                raise StrictContractError(
                    "blocked decision cannot set execution_allowed"
                )
            return
        if self.execution_allowed:
            if self.selected_engine is None:
                raise StrictContractError(
                    "execution_allowed=true requires selected_engine"
                )
        if self.selected_engine is not None:
            _require_nonempty_string(self.selected_engine, "decision.selected_engine")

    def to_dict(self) -> dict[str, Any]:
        return {
            "selected_engine": (
                None if self.selected_engine is None else self.selected_engine
            ),
            "execution_allowed": self.execution_allowed,
            "error_code": self.error_code,
        }

    @classmethod
    def from_dict(cls, data: object) -> "RouteDecision":
        values = _require_mapping(data, "RouteDecision")
        expected = {"selected_engine", "execution_allowed", "error_code"}
        unknown = sorted(str(key) for key in values if key not in expected)
        missing = sorted(expected - set(values))
        if unknown:
            raise StrictContractError(
                f"RouteDecision has unknown fields: {', '.join(unknown)}"
            )
        if missing:
            raise StrictContractError(
                f"RouteDecision has missing fields: {', '.join(missing)}"
            )
        return cls(
            selected_engine=values["selected_engine"],
            execution_allowed=values["execution_allowed"],
            error_code=values["error_code"],
        )


def plan_route(request: RouteRequest, context: RouteContext) -> RouteDecision:
    """Pure routing: no filesystem, no spawn, no binary probing.

    - ``auto`` selects the built-in ``rigid`` engine when it is registered.
    - explicit requests select the requested concrete engine when installed.
    - an uninstalled engine yields a blocked decision with
      ``error_code=ENGINE_NOT_INSTALLED`` (fail closed, single mechanism).
    - ``execution_allowed`` is derived from ``context.authorization`` only;
      ``allow_execute=false`` never yields an executable decision.
    """
    if request.engine_selector == ENGINE_SELECTOR_AUTO:
        target = EngineId.RIGID.value
    else:
        engine = request.requested_engine
        target = EngineId(engine).value
    capability = context.capability_for(target)
    if capability is None:
        return RouteDecision(
            selected_engine=None,
            execution_allowed=False,
            error_code=ENGINE_NOT_INSTALLED,
        )
    return RouteDecision(
        selected_engine=target,
        execution_allowed=context.authorization.allow_execute,
        error_code=None,
    )


__all__ = [
    "ENGINE_SELECTOR_AUTO",
    "ENGINE_SELECTOR_EXPLICIT",
    "RouteContext",
    "RouteDecision",
    "RouteRequest",
    "plan_route",
]
