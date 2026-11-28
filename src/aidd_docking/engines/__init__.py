"""Product-level engine layer: the EnginePlugin Protocol (audit §5.1).

Round 1 is a skeleton only: no production class implements this Protocol and
no executable engine exists. ``engines.rigid`` holds the built-in capability
descriptor, which is deliberately NOT an EnginePlugin implementation.

Dependency direction (audit §5.3): core contracts/routing/registry ->
EnginePlugin -> (OSS-RIGID-2 workflow) -> DockingBackend. Plugins may not
carry a parallel authorization switch; authorization is core-only.
"""
