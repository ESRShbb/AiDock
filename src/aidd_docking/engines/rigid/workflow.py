"""RigidWorkflow: project-level rigid docking sequence (OSS-RIGID-2 round 3).

Behavior authority (read-only, never imported here): the legacy
``run_project_workflow.py`` header — ``Sequences: validate -> preflight ->
guard -> prep -> runner -> report``. Defaults to dry-run; real execution is
an explicit request.

Defaults are fail-closed by construction (planner §14.3):

- dry-run only: the workflow never calls ``guarded_spawn`` or
  ``RigidEngine.execute`` unless ``request_execute=True`` is passed;
- three-condition guard on ``request_execute``: ① ``request_execute`` ②
  ``authorization.allow_execute is True`` (canonical core
  ``AuthorizationPolicy`` only) ③ an injected ``ProcessRunner``. Missing
  any → the workflow returns the engine-shaped ``blocked``
  ``ExecutionResult`` with ``EXECUTION_NOT_AUTHORIZED`` and zero artifacts,
  never a pretended dry-run success;
- serial lock: ``runner_mode``/``max_workers`` mirror ``RigidRunner``'s
  serial gate; any other value raises ``ValueError``. No parallel path
  exists and no speedup is claimed anywhere;
- preflight checks the engine capability only; external binaries are never
  probed and the capability card's ``required_external_tools=("vina",)``
  stays a pure declaration;
- preparation is a hook point only: ``run_preparation_guarded.py`` is NOT
  migrated; the bound job must already carry relative receptor/ligand
  paths, and a missing input blocks the workflow instead of being silently
  skipped or routed to a legacy script;
- the report stage keeps the public wire digest-bound
  (``ArtifactRef``/``ExecutionResult``); the legacy 30-column bare-path
  view exists only in ``engines.rigid.compat`` (shim 2A), never here.

Shim 2B (editing legacy entry points in place) stays unauthorized.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any
from dataclasses import dataclass
from aidd_docking.backends.contracts import BackendJob
from aidd_docking.core.authorization import AuthorizationPolicy
from aidd_docking.core.contracts import (
    DockingRequest,
    DryRunResult,
    EngineId,
    ExecutionResult,
    FailureRecord,
    ResultStatus,
)
from aidd_docking.core.errors import EXECUTION_NOT_AUTHORIZED
from aidd_docking.core.process import ProcessRunner
from aidd_docking.backends.vina import resolve_seed
from aidd_docking.engines.rigid.engine import JOB_NOT_BOUND_FAILURE_CODE, RigidEngine
from aidd_docking.engines.rigid.runner import SERIAL_MAX_WORKERS, SERIAL_RUNNER_MODE

STEP_VALIDATE = "validate"
STEP_PREFLIGHT = "preflight"
STEP_GUARD = "guard"
STEP_PREP = "prep"
STEP_RUN = "run"
STEP_REPORT = "report"
WORKFLOW_STEPS: tuple[str, ...] = (
    STEP_VALIDATE,
    STEP_PREFLIGHT,
    STEP_GUARD,
    STEP_PREP,
    STEP_RUN,
    STEP_REPORT,
)

REQUEST_INVALID_FAILURE_CODE = "REQUEST_INVALID"
SEED_GATE_REFUSED_FAILURE_CODE = "SEED_GATE_REFUSED"
CAPABILITY_REFUSED_FAILURE_CODE = "CAPABILITY_REFUSED"
PREP_INPUT_UNAVAILABLE_FAILURE_CODE = "PREP_INPUT_UNAVAILABLE"


@dataclass(frozen=True)
class RigidWorkflowReport:
    """Wire view of one recorded workflow sequence (never an execution claim).

    ``steps`` lists the executed step names in §14.3 order; a blocked
    sequence records fewer steps (the run stage never happened). Exactly
    one stage result is present: ``execution_result`` for the run stage of
    an authorized execute or a guard block, ``dry_run_result`` for the
    dry-run path. Workflow-level pre-run block failures (invalid request,
    seed gate, capability, missing prep input) are carried on ``failures``
    with no stage result — the workflow blocked before producing any.
    """

    steps: tuple[str, ...]
    request_execute: bool
    status: ResultStatus
    failures: tuple[FailureRecord, ...] = ()
    execution_result: ExecutionResult | None = None
    dry_run_result: DryRunResult | None = None

    def __post_init__(self) -> None:
        if not isinstance(self.request_execute, bool):
            raise ValueError("report.request_execute must be a bool")
        if not isinstance(self.steps, tuple) or not self.steps:
            raise ValueError("report.steps must be a non-empty tuple of step names")
        _index_of = {name: index for index, name in enumerate(WORKFLOW_STEPS)}
        if self.steps[0] != STEP_VALIDATE or self.steps[-1] != STEP_REPORT:
            raise ValueError(
                "report.steps must start with 'validate' and end with 'report'"
            )
        previous = -1
        for name in self.steps:
            if name not in _index_of:
                raise ValueError(f"unknown workflow step name: {name!r}")
            index = _index_of[name]
            if index <= previous:
                raise ValueError("report.steps must follow the §14.3 order")
            previous = index
        if not isinstance(self.status, ResultStatus):
            raise ValueError("report.status must be a ResultStatus member")
        object.__setattr__(
            self, "failures", _require_failure_tuple(self.failures)
        )
        if self.execution_result is not None and not isinstance(
            self.execution_result, ExecutionResult
        ):
            raise ValueError("report.execution_result must be None or ExecutionResult")
        if self.dry_run_result is not None and not isinstance(
            self.dry_run_result, DryRunResult
        ):
            raise ValueError("report.dry_run_result must be None or DryRunResult")
        if self.execution_result is not None and self.dry_run_result is not None:
            raise ValueError("report carries exactly one stage result")
        if self.status is ResultStatus.BLOCKED and self.dry_run_result is not None:
            raise ValueError("a blocked sequence has no dry-run stage result")
        if self.status is ResultStatus.BLOCKED and not self.failures and (
            self.execution_result is None or not self.execution_result.failures
        ):
            raise ValueError("a blocked sequence must carry failures")
        if self.execution_result is not None:
            if self.execution_result.status is not self.status:
                raise ValueError("report.status must mirror the stage result status")
            if self.status is ResultStatus.BLOCKED and (
                self.execution_result.artifacts or self.execution_result.scores
            ):
                raise ValueError("a blocked sequence cannot claim outputs")
        if self.dry_run_result is not None and self.dry_run_result.status is not self.status:
            raise ValueError("report.status must mirror the stage result status")

    @property
    def dry_run(self) -> bool:
        """``True`` unless the caller explicitly requested execution."""
        return not self.request_execute

    def to_dict(self) -> dict[str, Any]:
        return {
            "steps": list(self.steps),
            "request_execute": self.request_execute,
            "status": self.status.value,
            "failures": [item.to_dict() for item in self.failures],
            "execution_result": (
                None
                if self.execution_result is None
                else self.execution_result.to_dict()
            ),
            "dry_run_result": (
                None if self.dry_run_result is None else self.dry_run_result.to_dict()
            ),
        }


class RigidWorkflow:
    """Project-level rigid sequence; dry-run by default, serial by construction."""

    runner_mode = SERIAL_RUNNER_MODE
    max_workers = SERIAL_MAX_WORKERS

    def __init__(
        self,
        *,
        request: DockingRequest | None = None,
        job: BackendJob | None = None,
        engine: RigidEngine | None = None,
        process_runner: ProcessRunner | None = None,
        authorization: AuthorizationPolicy | None = None,
        request_execute: bool = False,
        root: str | Path | None = None,
        runner_mode: str = SERIAL_RUNNER_MODE,
        max_workers: int = SERIAL_MAX_WORKERS,
    ) -> None:
        if runner_mode != SERIAL_RUNNER_MODE or max_workers != SERIAL_MAX_WORKERS:
            raise ValueError(
                "parallel execution is not implemented in OSS-RIGID-2; keep "
                f"runner_mode={SERIAL_RUNNER_MODE!r} and "
                f"max_workers={SERIAL_MAX_WORKERS}"
            )
        if not isinstance(request_execute, bool):
            raise ValueError("request_execute must be a bool")
        if request is not None and not isinstance(request, DockingRequest):
            raise ValueError("workflow request must be a core DockingRequest")
        if job is not None and not isinstance(job, BackendJob):
            raise ValueError("workflow job must be a BackendJob")
        if engine is not None and not isinstance(engine, RigidEngine):
            raise ValueError("workflow engine must be a RigidEngine")
        self._request = request
        self._job = job
        self._authorization = authorization
        self._request_execute = request_execute
        self._input_root = Path(root) if root is not None else Path.cwd()
        self._engine = (
            engine
            if engine is not None
            else RigidEngine(process_runner=process_runner, job=job, root=root)
        )

    @property
    def request_execute(self) -> bool:
        return self._request_execute

    @property
    def dry_run(self) -> bool:
        return not self._request_execute

    def run(self, request: DockingRequest | None = None) -> RigidWorkflowReport:
        """Execute the recorded §14.3 sequence and return its wire report."""
        request = request if request is not None else self._request
        steps: list[str] = []

        failure = self._validate(request)
        steps.append(STEP_VALIDATE)
        if failure is not None:
            return self._pre_run_blocked(steps, failure)

        failure = self._preflight()
        steps.append(STEP_PREFLIGHT)
        if failure is not None:
            return self._pre_run_blocked(steps, failure)

        guard_result = self._guard(request)
        steps.append(STEP_GUARD)
        if guard_result is not None:
            return RigidWorkflowReport(
                steps=tuple(steps + [STEP_REPORT]),
                request_execute=self._request_execute,
                status=ResultStatus.BLOCKED,
                execution_result=guard_result,
            )

        failure = self._prep()
        steps.append(STEP_PREP)
        if failure is not None:
            return self._pre_run_blocked(steps, failure)

        execution_result: ExecutionResult | None = None
        dry_run_result: DryRunResult | None = None
        if self._request_execute:
            execution_result = self._engine.execute(request, self._authorization)
        else:
            dry_run_result = self._engine.dry_run(request, self._authorization)
        steps.append(STEP_RUN)

        steps.append(STEP_REPORT)
        status = (
            execution_result.status if execution_result is not None else dry_run_result.status
        )
        return RigidWorkflowReport(
            steps=tuple(steps),
            request_execute=self._request_execute,
            status=status,
            execution_result=execution_result,
            dry_run_result=dry_run_result,
        )

    # ------------------------------------------------- stages (§14.3 order)

    def _validate(self, request: DockingRequest | None) -> FailureRecord | None:
        """Stage 1: core request identity and the frozen|variance seed gate."""
        if not isinstance(request, DockingRequest):
            return FailureRecord(
                code=REQUEST_INVALID_FAILURE_CODE,
                message="workflow requires a core DockingRequest",
            )
        if self._job is not None:
            try:
                resolve_seed(self._job)
            except ValueError as exc:
                return FailureRecord(code=SEED_GATE_REFUSED_FAILURE_CODE, message=str(exc))
        return None

    def _preflight(self) -> FailureRecord | None:
        """Stage 2: capability check only; never probes for external binaries."""
        capability = self._engine.capability()
        if not (capability.installed and capability.loadable):
            return FailureRecord(
                code=CAPABILITY_REFUSED_FAILURE_CODE,
                message="preflight refused: engine capability is not installed/loadable",
            )
        return None

    def _guard(self, request: DockingRequest) -> ExecutionResult | None:
        """Stage 3: three-condition gate; None = pass (dry-run mode passes).

        Dry-run mode never spawns, so the guard passes without authorization
        or a runner. ``request_execute`` requires a bound job, the canonical
        ``allow_execute`` flag, and an injected process runner; missing any
        returns the engine-shaped blocked result instead of a pretended
        dry-run success.
        """
        if not self._request_execute:
            return None
        if self._job is None:
            return self._blocked(
                request,
                JOB_NOT_BOUND_FAILURE_CODE,
                "request_execute requires a bound BackendJob with relative "
                "receptor/ligand inputs",
            )
        policy = self._authorization
        if not isinstance(policy, AuthorizationPolicy) or policy.allow_execute is not True:
            return self._blocked(
                request,
                EXECUTION_NOT_AUTHORIZED,
                "request_execute requires AuthorizationPolicy.allow_execute=true",
            )
        if self._engine.process_runner is None:
            return self._blocked(
                request,
                EXECUTION_NOT_AUTHORIZED,
                "request_execute requires an injected ProcessRunner; spawning "
                "is refused by default",
            )
        return None

    def _prep(self) -> FailureRecord | None:
        """Stage 4: hook only — inputs must already be present as relative paths."""
        if self._job is None:
            return FailureRecord(
                code=JOB_NOT_BOUND_FAILURE_CODE,
                message="prep requires relative receptor/ligand inputs; "
                "preparation is a hook point only and run_preparation_guarded.py "
                "is not migrated in OSS-RIGID-2",
            )
        if self._request_execute:
            for relative in (self._job.receptor_pdbqt, self._job.ligand_pdbqt):
                path = self._input_root / relative
                try:
                    path.resolve().relative_to(self._input_root.resolve())
                    if path.is_symlink() or not path.is_file() or path.stat().st_size == 0:
                        raise ValueError("input must be a nonempty regular file")
                except (OSError, ValueError) as exc:
                    return FailureRecord(
                        code=PREP_INPUT_UNAVAILABLE_FAILURE_CODE,
                        message=f"preparation input unavailable: {relative}: {exc}",
                    )
        return None

    # ------------------------------------------------------------ helpers

    def _blocked(self, request: DockingRequest, code: str, message: str) -> ExecutionResult:
        """Engine-shaped blocked result: empty outputs, stable failure code."""
        return ExecutionResult(
            case_id=request.case_id,
            job_id=request.job_id,
            requested_engine=EngineId.RIGID,
            selected_engine=None,
            status=ResultStatus.BLOCKED,
            artifacts=(),
            pose_count=0,
            warnings=(),
            failures=(FailureRecord(code=code, message=message),),
        )

    def _pre_run_blocked(
        self,
        steps: list[str],
        failure: FailureRecord,
    ) -> RigidWorkflowReport:
        return RigidWorkflowReport(
            steps=tuple(steps + [STEP_REPORT]),
            request_execute=self._request_execute,
            status=ResultStatus.BLOCKED,
            failures=(failure,),
        )


def _require_failure_tuple(value: Any) -> tuple[FailureRecord, ...]:
    if not isinstance(value, tuple) or any(
        not isinstance(item, FailureRecord) for item in value
    ):
        raise ValueError("report.failures must be a tuple of FailureRecord")
    return value


__all__ = [
    "CAPABILITY_REFUSED_FAILURE_CODE",
    "PREP_INPUT_UNAVAILABLE_FAILURE_CODE",
    "REQUEST_INVALID_FAILURE_CODE",
    "SEED_GATE_REFUSED_FAILURE_CODE",
    "STEP_GUARD",
    "STEP_PREP",
    "STEP_PREFLIGHT",
    "STEP_REPORT",
    "STEP_RUN",
    "STEP_VALIDATE",
    "WORKFLOW_STEPS",
    "RigidWorkflow",
    "RigidWorkflowReport",
]
