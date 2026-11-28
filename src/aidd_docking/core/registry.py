"""Engine registry: built-in static rigid registration + lazy plugin metadata.

P2-01: the built-in Rigid engine is statically registered here; it is never
discovered through entry points. P2-02: optional plugin discovery reads
``importlib.metadata`` entry point metadata only (group
``aidd_docking.engines``) and must never import plugin modules. Built-in
loading covers ``rigid`` only as of OSS-RIGID-2 and returns a fail-closed
``RigidEngine(process_runner=None)``; optional plugins stay un-loaded,
unknown ids refuse with ``PLUGIN_LOAD_FAILED``, and ``EntryPoint.load()``
is never called.
"""

from __future__ import annotations

import importlib.metadata
from dataclasses import dataclass
from typing import Collection

from aidd_docking.core.capabilities import EngineCapability
from aidd_docking.core.errors import (
    DuplicateEngineIdError,
    EngineDependencyUnavailableError,
    EngineNotInstalledError,
    PluginApiIncompatibleError,
    PluginLoadFailedError,
)

from aidd_docking.engines.rigid.descriptor import RigidDescriptor
from aidd_docking.engines.rigid.engine import RigidEngine

PLUGIN_ENTRY_POINT_GROUP = "aidd_docking.engines"

@dataclass(frozen=True)
class PluginMetadata:
    """Lazy entry-point metadata; importing the target module is forbidden."""

    engine_id: str
    module: str
    attr: str | None
    group: str


def _descriptor_capability(descriptor: object) -> EngineCapability:
    capability_method = getattr(descriptor, "capability", None)
    if not callable(capability_method):
        raise PluginApiIncompatibleError(
            "registered engine object must expose capability() -> EngineCapability"
        )
    try:
        capability = capability_method()
    except PluginApiIncompatibleError:
        raise
    except Exception as exc:  # noqa: BLE001 - converted to a stable registry error
        raise PluginApiIncompatibleError(
            f"capability() raised {type(exc).__name__}: {exc}"
        ) from exc
    if not isinstance(capability, EngineCapability):
        raise PluginApiIncompatibleError(
            "capability() must return an EngineCapability"
        )
    declared = getattr(descriptor, "engine_id", None)
    if isinstance(declared, str) and declared != capability.engine_id:
        raise PluginApiIncompatibleError(
            "descriptor.engine_id disagrees with capability.engine_id"
        )
    return capability


class EngineRegistry:
    """Static engine registry for built-in engines (round 1: rigid only)."""

    def __init__(self) -> None:
        self._descriptors: dict[str, object] = {}
        self._capabilities: dict[str, EngineCapability] = {}

    def register_descriptor(self, descriptor: object) -> EngineCapability:
        capability = _descriptor_capability(descriptor)
        engine_id = capability.engine_id
        if engine_id in self._descriptors:
            raise DuplicateEngineIdError(
                f"engine id already registered: {engine_id}",
                details={"engine_id": engine_id},
            )
        self._descriptors[engine_id] = descriptor
        self._capabilities[engine_id] = capability
        return capability

    def get_descriptor(self, engine_id: str) -> object:
        try:
            return self._descriptors[engine_id]
        except KeyError:
            raise EngineNotInstalledError(
                f"engine is not installed: {engine_id}",
                details={"engine_id": engine_id},
            ) from None

    def get_capability(self, engine_id: str) -> EngineCapability:
        try:
            return self._capabilities[engine_id]
        except KeyError:
            raise EngineNotInstalledError(
                f"engine is not installed: {engine_id}",
                details={"engine_id": engine_id},
            ) from None

    def installed_engine_ids(self) -> tuple[str, ...]:
        return tuple(self._descriptors)

    def list_capabilities(self) -> tuple[EngineCapability, ...]:
        return tuple(self._capabilities.values())


_DEFAULT_REGISTRY = EngineRegistry()
_DEFAULT_REGISTRY.register_descriptor(RigidDescriptor())


def get_descriptor(engine_id: str) -> object:
    return _DEFAULT_REGISTRY.get_descriptor(engine_id)


def get_capability(engine_id: str) -> EngineCapability:
    return _DEFAULT_REGISTRY.get_capability(engine_id)


def register_descriptor(descriptor: object) -> EngineCapability:
    return _DEFAULT_REGISTRY.register_descriptor(descriptor)


def list_capabilities() -> tuple[EngineCapability, ...]:
    """Static capabilities only; plugin capabilities require a real load."""
    return _DEFAULT_REGISTRY.list_capabilities()


def installed_engine_ids() -> tuple[str, ...]:
    return _DEFAULT_REGISTRY.installed_engine_ids()


def list_engines() -> tuple[str, ...]:
    """Static engine ids plus lazy plugin metadata ids (never imports plugins)."""
    static = _DEFAULT_REGISTRY.installed_engine_ids()
    plugin_ids = tuple(
        metadata.engine_id
        for metadata in list_plugin_metadata()
        if metadata.engine_id not in static
    )
    return static + plugin_ids


def list_plugin_metadata(
    group: str = PLUGIN_ENTRY_POINT_GROUP,
) -> tuple[PluginMetadata, ...]:
    """Read entry point metadata only; ``EntryPoint.load()`` is never called."""
    selected = importlib.metadata.entry_points(group=group)
    metadata: list[PluginMetadata] = []
    for entry_point in selected:
        module, _, attr = entry_point.value.partition(":")
        metadata.append(
            PluginMetadata(
                engine_id=entry_point.name,
                module=module,
                attr=attr or None,
                group=group,
            )
        )
    return tuple(metadata)


def load_engine(engine_id: str) -> object:
    """Built-in load: only ``rigid``, returning a fail-closed ``RigidEngine``.

    The loaded engine has ``process_runner=None``: real execution still
    requires an explicit runner injection at the construction site. Optional
    plugins are never loaded here (no ``EntryPoint.load()``, no binary
    probing); unknown ids refuse with ``PLUGIN_LOAD_FAILED``.
    """
    if engine_id == "rigid":
        return RigidEngine(process_runner=None)
    raise PluginLoadFailedError(
        f"engine {engine_id!r} is not a built-in loadable engine; optional "
        "plugins are not loaded through entry points",
        details={"engine_id": engine_id},
    )


def check_required_external_tools(
    capability: EngineCapability,
    *,
    available_tools: Collection[str] = (),
) -> None:
    """Pure declared-vs-provided dependency check; never probes binaries."""
    present = set(available_tools)
    missing = tuple(
        tool for tool in capability.required_external_tools if tool not in present
    )
    if missing:
        raise EngineDependencyUnavailableError(
            f"engine {capability.engine_id!r} requires unavailable external "
            f"tools: {', '.join(missing)}",
            details={
                "engine_id": capability.engine_id,
                "missing": list(missing),
            },
        )


__all__ = [
    "PLUGIN_ENTRY_POINT_GROUP",
    "EngineRegistry",
    "PluginMetadata",
    "check_required_external_tools",
    "get_capability",
    "get_descriptor",
    "installed_engine_ids",
    "list_capabilities",
    "list_engines",
    "list_plugin_metadata",
    "load_engine",
    "register_descriptor",
]
