"""RigidEngine: the only ``EnginePlugin`` implementation (OSS-RIGID-2).

Execution is fail-closed by construction. ``execute(request, authorization)``
spawns only when ALL three conditions hold (§12.5):

1. the caller invoked ``execute()`` — ``plan()`` / ``dry_run()`` never spawn;
2. ``authorization.allow_execute is True`` (the canonical core policy);
3. a ``ProcessRunner`` was injected at construction (default ``None`` →
   refuse before any process is created).

Missing any condition → ``ExecutionResult(status=blocked)`` with failure
code ``EXECUTION_NOT_AUTHORIZED``, empty artifacts, ``pose_count=0`` and
empty scores. There is no parallel authorization switch and no module-level
override; the legacy module-level RIGID-1 authorization constant stays out
of this package.

The engine is bound to one ``BackendJob`` at construction (per-job engine,
mirroring the legacy chain); the project-level workflow that builds jobs
from manifests belongs to OSS-RIGID-3-era work and is out of scope here.
The capability card keeps the PLANNER-approved OSS-RIGID-2 wording while
the descriptor card stays untouched (P1-03 working decision #4 split).
"""

from __future__ import annotations

from pathlib import Path

from aidd_docking.backends.base import DockingBackend
from aidd_docking.backends.contracts import BackendJob
from aidd_docking.backends.vina import VinaBackend
from aidd_docking.core.authorization import AuthorizationPolicy
from aidd_docking.core.capabilities import EngineCapability
from aidd_docking.core.contracts import (
    DockingRequest,
    DryRunResult,
    EngineId,
    ExecutionResult,
    FailureRecord,
    PlanResult,
    PlanStatus,
    ResultStatus,
)
from aidd_docking.core.errors import (
    EXECUTION_NOT_AUTHORIZED,
    StrictContractError,
)
from aidd_docking.core.process import ProcessRunner
from aidd_docking.engines.rigid.descriptor import (
    RIGID_DESCRIPTOR_API_VERSION,
    RIGID_ENGINE_ID,
)
from aidd_docking.engines.rigid.result import normalize_rigid_execution
from aidd_docking.engines.rigid.runner import RigidRunner

JOB_NOT_BOUND_FAILURE_CODE = "JOB_NOT_BOUND"


class RigidEngine:
    """Product-level Rigid engine plugin (single-job binding, fail-closed)."""

    engine_id = RIGID_ENGINE_ID
    api_version = RIGID_DESCRIPTOR_API_VERSION

    def __init__(
        self,
        *,
        process_runner: ProcessRunner | None = None,
        backend: DockingBackend | None = None,
        runner: RigidRunner | None = None,
        job: BackendJob | None = None,
        root: str | Path | None = None,
    ) -> None:
        self._process_runner = process_runner
        self._backend = backend if backend is not None else VinaBackend()
        self._runner = (
            runner
            if runner is not None
            else RigidRunner(self._backend, process_runner=process_runner)
        )
        self._job = job
        self._root = root

    @property
    def process_runner(self) -> ProcessRunner | None:
        """The injected runner; ``None`` keeps ``execute()`` fail-closed."""
        return self._process_runner

    def capability(self) -> EngineCapability:
        """OSS-RIGID-2 engine card (PLANNER wording, P1-03 WD#4 split)."""
        return EngineCapability(
            engine_id=RIGID_ENGINE_ID,
            api_version=RIGID_DESCRIPTOR_API_VERSION,
            installed=True,
            loadable=True,
            engine_available=True,
            engineering_status="engineering_implemented",
            real_backend_status="real_backend_smoke_passed",
            method_validation_status="method_validation_failed",
            validated=False,
            recommended=False,
            maturity="experimental",
            supported_operations=("capability", "plan", "dry_run", "execute"),
            required_external_tools=("vina",),
            limitations=(
                "experimental research preview",
                "execute is fail-closed without allow_execute and an injected "
                "ProcessRunner; OSS-RIGID-2 does not run Vina",
                "engine_available does not authorize execution",
            ),
        )

    def plan(
        self, request: DockingRequest, authorization: AuthorizationPolicy | None = None
    ) -> PlanResult:
        """Planning stage: never spawns; authorization only informs the flag."""
        _require_request(request)
        allowed = (
            authorization.allow_execute
            if isinstance(authorization, AuthorizationPolicy)
            else False
        )
        return PlanResult(
            case_id=request.case_id,
            job_id=request.job_id,
            requested_engine=EngineId.RIGID,
            status=PlanStatus.READY,
            execution_allowed=allowed,
        )

    def dry_run(
        self, request: DockingRequest, authorization: AuthorizationPolicy | None = None
    ) -> DryRunResult:
        """Validate and preview the command; never spawns, never writes."""
        _require_request(request)
        if self._job is None:
            return DryRunResult(
                case_id=request.case_id,
                job_id=request.job_id,
                requested_engine=EngineId.RIGID,
                status=ResultStatus.BLOCKED,
                failures=(
                    FailureRecord(
                        code=JOB_NOT_BOUND_FAILURE_CODE,
                        message="no BackendJob bound to this engine; dry-run "
                        "requires a bound job",
                    ),
                ),
            )
        command = self._backend.build_command(self._job, dry_run=True)
        return DryRunResult(
            case_id=request.case_id,
            job_id=request.job_id,
            requested_engine=EngineId.RIGID,
            status=ResultStatus.COMPLETED,
            expected_artifacts=(command.config,),
        )

    def execute(
        self, request: DockingRequest, authorization: AuthorizationPolicy
    ) -> ExecutionResult:
        """Three-condition gate, then the serial bounded-spawn pipeline."""
        _require_request(request)
        if not isinstance(authorization, AuthorizationPolicy):
            return self._blocked(
                request,
                "authorization gate requires the canonical core AuthorizationPolicy",
            )
        if authorization.allow_execute is not True:
            return self._blocked(
                request, "execution requires AuthorizationPolicy.allow_execute=true"
            )
        if self._process_runner is None:
            return self._blocked(
                request,
                "no process runner injected; spawning is refused by default",
            )
        if self._job is None:
            raise StrictContractError(
                "RigidEngine has no bound BackendJob; bind one at construction "
                "before execute()"
            )
        run = self._runner.run_job(self._job, root=self._root)
        return normalize_rigid_execution(
            request=request,
            job=self._job,
            command=run.command,
            outcome=run.outcome,
            backend_result=run.backend_result,
            backend=self._backend,
            root=self._root,
        )

    def _blocked(self, request: DockingRequest, reason: str) -> ExecutionResult:
        """Gate-failed result: blocked, empty outputs, stable failure code."""
        return ExecutionResult(
            case_id=request.case_id,
            job_id=request.job_id,
            requested_engine=EngineId.RIGID,
            selected_engine=None,
            status=ResultStatus.BLOCKED,
            artifacts=(),
            pose_count=0,
            warnings=(),
            failures=(FailureRecord(code=EXECUTION_NOT_AUTHORIZED, message=reason),),
        )


def _require_request(request: DockingRequest) -> None:
    if not isinstance(request, DockingRequest):
        raise StrictContractError("engine stages require a core DockingRequest")


__all__ = ["JOB_NOT_BOUND_FAILURE_CODE", "RigidEngine"]
