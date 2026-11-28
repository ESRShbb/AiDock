"""AuthorizationPolicy: the single canonical authorization source (P1-03).

P1-03-R1 §4.3: TE1's single-field policy is retired; the public package keeps
exactly the audit §8.3 five-field shape. Plugins, descriptors and backend
protocols must never carry a parallel authorization switch;
``require_execute_authorized`` is the core gate every execution path must pass.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Mapping

from aidd_docking.core.errors import (
    ExecutionNotAuthorizedError,
    StrictContractError,
)


def _require_mapping(data: object, label: str) -> Mapping[str, Any]:
    if not isinstance(data, Mapping):
        raise StrictContractError(f"{label} must be an object")
    return data


def _require_bool(value: object, field_name: str) -> bool:
    if not isinstance(value, bool):
        raise StrictContractError(f"{field_name} must be a boolean")
    return value


def _require_optional_nonempty_string(value: object, field_name: str) -> str | None:
    if value is None:
        return None
    if not isinstance(value, str) or not value.strip():
        raise StrictContractError(f"{field_name} must be None or a non-empty string")
    return value


@dataclass(frozen=True)
class AuthorizationPolicy:
    """Audit §8.3 five-field policy; every gate defaults to deny."""

    allow_execute: bool = False
    allow_md: bool = False
    allow_gpu: bool = False
    gpu_target: str | None = None
    frozen_protocol_digest: str | None = None

    def __post_init__(self) -> None:
        _require_bool(self.allow_execute, "policy.allow_execute")
        _require_bool(self.allow_md, "policy.allow_md")
        _require_bool(self.allow_gpu, "policy.allow_gpu")
        _require_optional_nonempty_string(self.gpu_target, "policy.gpu_target")
        _require_optional_nonempty_string(
            self.frozen_protocol_digest, "policy.frozen_protocol_digest"
        )

    def to_dict(self) -> dict[str, Any]:
        return {
            "allow_execute": self.allow_execute,
            "allow_md": self.allow_md,
            "allow_gpu": self.allow_gpu,
            "gpu_target": self.gpu_target,
            "frozen_protocol_digest": self.frozen_protocol_digest,
        }

    @classmethod
    def from_dict(cls, data: object) -> "AuthorizationPolicy":
        values = _require_mapping(data, "AuthorizationPolicy")
        expected = {
            "allow_execute",
            "allow_md",
            "allow_gpu",
            "gpu_target",
            "frozen_protocol_digest",
        }
        unknown = sorted(str(key) for key in values if key not in expected)
        missing = sorted(expected - set(values))
        if unknown:
            raise StrictContractError(
                f"AuthorizationPolicy has unknown fields: {', '.join(unknown)}"
            )
        if missing:
            raise StrictContractError(
                f"AuthorizationPolicy has missing fields: {', '.join(missing)}"
            )
        return cls(
            allow_execute=_require_bool(values["allow_execute"], "policy.allow_execute"),
            allow_md=_require_bool(values["allow_md"], "policy.allow_md"),
            allow_gpu=_require_bool(values["allow_gpu"], "policy.allow_gpu"),
            gpu_target=_require_optional_nonempty_string(
                values["gpu_target"], "policy.gpu_target"
            ),
            frozen_protocol_digest=_require_optional_nonempty_string(
                values["frozen_protocol_digest"], "policy.frozen_protocol_digest"
            ),
        )


def require_execute_authorized(policy: AuthorizationPolicy) -> None:
    """Core execution gate.

    Raises ``ExecutionNotAuthorizedError`` (code ``EXECUTION_NOT_AUTHORIZED``)
    unless ``policy`` is the canonical core policy with ``allow_execute=True``.
    Passing any non-core object fails closed so plugins cannot bypass the
    core authorization source.
    """
    if not isinstance(policy, AuthorizationPolicy):
        raise ExecutionNotAuthorizedError(
            "authorization gate requires the canonical core AuthorizationPolicy"
        )
    if policy.allow_execute is not True:
        raise ExecutionNotAuthorizedError(
            "execution requires AuthorizationPolicy.allow_execute=true"
        )


__all__ = ["AuthorizationPolicy", "require_execute_authorized"]
