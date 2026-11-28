"""Built-in Rigid engine layer (OSS-RIGID-2).

``descriptor.py`` keeps the OSS-RIGID-1 capability card and stays a pure
metadata object (never an ``EnginePlugin``). ``engine.py`` ships the only
``EnginePlugin`` implementation with the three-condition execution gate;
``runner.py`` the serial single-job pipeline; ``policy.py`` the docking step
policy (exact-match flags-only allowlist); ``result.py`` the normalization
from bounded-spawn/backend-parse outcomes onto the product wire.
``workflow.py`` the project-level dry-run-by-default sequence (validate →
preflight → guard → prep → run → report); ``compat.py`` the shim 2A
translation layer (package wire ⇄ legacy 30/4/7-column views; 2B
unauthorized).
"""

from aidd_docking.engines.rigid.compat import (
    FAILED_FIELDS,
    INBOUND_FIELDS,
    INBOUND_MODES,
    SUMMARY_FIELDS,
    WARNING_FIELDS,
    ManifestInbound,
    translate_inbound_manifest_row,
    translate_outbound_failed_row,
    translate_outbound_result,
    translate_outbound_warning_rows,
)
from aidd_docking.engines.rigid.descriptor import (
    RIGID_DESCRIPTOR_API_VERSION,
    RIGID_ENGINE_ID,
    RigidDescriptor,
)
from aidd_docking.engines.rigid.engine import RigidEngine
from aidd_docking.engines.rigid.policy import (
    RIGID_DOCKING_STEP,
    SpawnStepPolicy,
    docking_step_policy,
)
from aidd_docking.engines.rigid.result import (
    FAILURE_CODE_PARSE_FAILED,
    FAILURE_CODE_STDERR_CAP,
    FAILURE_CODE_STDOUT_CAP,
    FAILURE_CODE_TIMEOUT,
    argv_digest,
    load_scores_from_report,
    normalize_rigid_execution,
)
from aidd_docking.engines.rigid.runner import RigidRunner, RunnerJobOutcome
from aidd_docking.engines.rigid.workflow import (
    WORKFLOW_STEPS,
    RigidWorkflow,
    RigidWorkflowReport,
)

__all__ = [
    "FAILED_FIELDS",
    "FAILURE_CODE_PARSE_FAILED",
    "FAILURE_CODE_STDERR_CAP",
    "FAILURE_CODE_STDOUT_CAP",
    "FAILURE_CODE_TIMEOUT",
    "INBOUND_FIELDS",
    "INBOUND_MODES",
    "RIGID_DESCRIPTOR_API_VERSION",
    "RIGID_DOCKING_STEP",
    "RIGID_ENGINE_ID",
    "SUMMARY_FIELDS",
    "WARNING_FIELDS",
    "WORKFLOW_STEPS",
    "ManifestInbound",
    "RigidDescriptor",
    "RigidEngine",
    "RigidRunner",
    "RigidWorkflow",
    "RigidWorkflowReport",
    "RunnerJobOutcome",
    "SpawnStepPolicy",
    "argv_digest",
    "docking_step_policy",
    "load_scores_from_report",
    "normalize_rigid_execution",
    "translate_inbound_manifest_row",
    "translate_outbound_failed_row",
    "translate_outbound_result",
    "translate_outbound_warning_rows",
]
