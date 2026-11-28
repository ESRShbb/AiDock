"""Backend registry: static registration for docking backends only.

Strictly name- and responsibility-separated from ``core/registry.py``: this
module registers backend adapters (``backend_id`` -> backend object) and does
nothing else. It never discovers product plugins, never reads JSON config,
never probes binaries. ``QuickVina2`` and ``Smina`` are deliberately not
implemented and not registered (round-1 product positioning: Vina-only
experimental preview).

Duplicate and unknown ids fail closed with module-local errors; no new
stable error codes were added to ``core/errors.py`` this round.
"""

from __future__ import annotations

from aidd_docking.backends.vina import VinaBackend


class DuplicateBackendIdError(ValueError):
    """A backend id was registered twice on the same registry."""


class BackendNotRegisteredError(ValueError):
    """No backend is registered under the requested id."""


class BackendRegistry:
    """Static backend registry (round 1: ``vina`` only)."""

    def __init__(self) -> None:
        self._backends: dict[str, object] = {}

    def register_backend(self, backend: object) -> None:
        backend_id = getattr(backend, "backend_id", None)
        if not isinstance(backend_id, str) or not backend_id.strip():
            raise TypeError("backend must expose a non-empty backend_id")
        if backend_id in self._backends:
            raise DuplicateBackendIdError(
                f"backend id already registered: {backend_id}"
            )
        self._backends[backend_id] = backend

    def get_backend(self, backend_id: str) -> object:
        try:
            return self._backends[backend_id]
        except KeyError:
            raise BackendNotRegisteredError(
                f"no backend registered under id: {backend_id}"
            ) from None

    def registered_backend_ids(self) -> tuple[str, ...]:
        return tuple(self._backends)


_DEFAULT_REGISTRY = BackendRegistry()
_DEFAULT_REGISTRY.register_backend(VinaBackend())


def get_backend(backend_id: str) -> object:
    return _DEFAULT_REGISTRY.get_backend(backend_id)


def register_backend(backend: object) -> None:
    _DEFAULT_REGISTRY.register_backend(backend)


def registered_backend_ids() -> tuple[str, ...]:
    return _DEFAULT_REGISTRY.registered_backend_ids()


__all__ = [
    "BackendNotRegisteredError",
    "BackendRegistry",
    "DuplicateBackendIdError",
    "get_backend",
    "register_backend",
    "registered_backend_ids",
]
