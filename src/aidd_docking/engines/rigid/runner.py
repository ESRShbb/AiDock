"""RigidRunner: single-job execution pipeline (OSS-RIGID-2, serial by default).

Pipeline per job: backend config → flags-only command → bounded spawn
(``guarded_spawn``) → backend parse → normalization into the product
``ExecutionResult`` (see ``engines.rigid.result``).

Defaults are deliberately conservative: ``runner_mode="serial"`` and
``max_workers=1``. No parallel execution path exists in OSS-RIGID-2 and no
speedup is claimed anywhere; other values are refused fail-closed rather
than silently ignored. The process runner is injected at construction and
defaults to ``None``: ``run_job`` refuses before any pipeline side effect
until a runner is explicitly injected (fail-closed by construction).
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from aidd_docking.backends.base import DockingBackend
from aidd_docking.backends.contracts import BackendCommand, BackendJob, BackendResult
from aidd_docking.core.errors import ExecutionNotAuthorizedError
from aidd_docking.core.process import (
    DEFAULT_MAX_STDERR_BYTES,
    DEFAULT_MAX_STDOUT_BYTES,
    DEFAULT_TIMEOUT_SECONDS,
    ProcessRunner,
    SpawnOutcome,
    guarded_spawn,
)
from aidd_docking.engines.rigid.policy import docking_step_policy

SERIAL_RUNNER_MODE = "serial"
SERIAL_MAX_WORKERS = 1


@dataclass(frozen=True)
class RunnerJobOutcome:
    """Raw pipeline result for one job, prior to product normalization."""

    command: BackendCommand
    outcome: SpawnOutcome
    backend_result: BackendResult | None


def _root(base: str | Path | None) -> Path:
    return Path(base) if base is not None else Path.cwd()


class RigidRunner:
    """Serial single-job pipeline over a ``DockingBackend``."""

    runner_mode = SERIAL_RUNNER_MODE

    def __init__(
        self,
        backend: DockingBackend,
        *,
        process_runner: ProcessRunner | None = None,
        runner_mode: str = SERIAL_RUNNER_MODE,
        max_workers: int = SERIAL_MAX_WORKERS,
        timeout_s: float = DEFAULT_TIMEOUT_SECONDS,
        max_stdout_bytes: int = DEFAULT_MAX_STDOUT_BYTES,
        max_stderr_bytes: int = DEFAULT_MAX_STDERR_BYTES,
    ) -> None:
        if runner_mode != SERIAL_RUNNER_MODE or max_workers != SERIAL_MAX_WORKERS:
            raise ValueError(
                "parallel execution is not implemented in OSS-RIGID-2; keep "
                f"runner_mode={SERIAL_RUNNER_MODE!r} and max_workers={SERIAL_MAX_WORKERS}"
            )
        self._backend = backend
        self._process_runner = process_runner
        self._timeout_s = timeout_s
        self._max_stdout_bytes = max_stdout_bytes
        self._max_stderr_bytes = max_stderr_bytes

    @property
    def process_runner(self) -> ProcessRunner | None:
        """The injected runner; ``None`` keeps the pipeline fail-closed."""
        return self._process_runner

    def run_job(self, job: BackendJob, *, root: str | Path | None = None) -> RunnerJobOutcome:
        """config → command → bounded spawn → parse (skipped on violation)."""
        if self._process_runner is None:
            raise ExecutionNotAuthorizedError(
                "no process runner injected; RigidRunner refuses to run a job"
            )
        base = _root(root)
        self._backend.build_config(job, root=base)
        command = self._backend.build_command(job, dry_run=False)
        policy = docking_step_policy(
            command.argv,
            timeout_s=self._timeout_s,
            max_stdout_bytes=self._max_stdout_bytes,
            max_stderr_bytes=self._max_stderr_bytes,
        )
        outcome = guarded_spawn(
            command.argv,
            runner=self._process_runner,
            allowlist=(policy.allowed_argv,),
            timeout_s=policy.timeout_s,
            max_stdout_bytes=policy.max_stdout_bytes,
            max_stderr_bytes=policy.max_stderr_bytes,
        )
        if outcome.violation is not None:
            return RunnerJobOutcome(
                command=command, outcome=outcome, backend_result=None
            )
        backend_result = self._backend.parse_results(command, root=base)
        return RunnerJobOutcome(
            command=command, outcome=outcome, backend_result=backend_result
        )


__all__ = ["SERIAL_MAX_WORKERS", "SERIAL_RUNNER_MODE", "RunnerJobOutcome", "RigidRunner"]
