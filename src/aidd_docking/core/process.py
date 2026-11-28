"""Bounded process-spawn seam for aidd_docking (OSS-RIGID-2 round 1).

This module is the ONLY module in ``src/aidd_docking`` permitted to import
the stdlib process-execution module; every other module is text- and
AST-scanned by the auditor suite. The seam is fail-closed by construction:

- ``guarded_spawn(argv, runner=None, ...)`` refuses BEFORE any process is
  created when no runner is injected (the default), raising
  ``ExecutionNotAuthorizedError`` (code ``EXECUTION_NOT_AUTHORIZED``).
- argv must exactly match one entry of the caller-provided allowlist; the
  default allowlist is empty, so every argv is refused unless the caller
  injects one.
- timeout and stdout/stderr byte caps are recorded as typed violations and
  are never presented as a normal completion.

``StdlibProcessRunner`` must never be a default value, a module-level singleton, or an implicit
fallback inside ``guarded_spawn``: real execution requires an explicit
injection at an auditable call site. No shell invocation; no binary
probing at import time.

Design source (read-only): ``ifd_engine/rigid_spawn.py`` (injected runner,
exact-match allowlist, timeout, output caps). No new stable error codes were
added to ``core/errors.py`` this round.
"""

from __future__ import annotations

import math
import os
import selectors
import signal
import subprocess
import time
from dataclasses import dataclass
from typing import Iterable, Protocol

from aidd_docking.core.errors import ExecutionNotAuthorizedError

VIOLATION_TIMEOUT = "timeout"
VIOLATION_STDOUT_CAP = "stdout_cap"
VIOLATION_STDERR_CAP = "stderr_cap"

DEFAULT_TIMEOUT_SECONDS = 60.0
DEFAULT_MAX_STDOUT_BYTES = 1_048_576
DEFAULT_MAX_STDERR_BYTES = 1_048_576


class SpawnAllowlistError(ValueError):
    """argv failed the exact-match allowlist check before any spawn."""


@dataclass(frozen=True)
class RunnerResult:
    """Normalized outcome of one process invocation.

    ``returncode is None`` with ``timed_out=True`` marks an interrupted run;
    a timeout is a violation, never a normal completion.
    """

    returncode: int | None
    stdout: bytes
    stderr: bytes
    timed_out: bool
    stdout_truncated: bool = False
    stderr_truncated: bool = False


class ProcessRunner(Protocol):
    """Injection point for process execution; default is always ``None``.

    The seam calls ``runner.run(argv, timeout_s=..., max_stdout_bytes=...,
    max_stderr_bytes=...)`` — one explicit method, no implicit fallbacks.
    """

    def run(
        self,
        argv: tuple[str, ...],
        *,
        timeout_s: float,
        max_stdout_bytes: int,
        max_stderr_bytes: int,
        cwd: str | None = None,
    ) -> RunnerResult: ...


@dataclass(frozen=True)
class SpawnOutcome:
    """Typed result of a guarded spawn (success or violation)."""

    argv: tuple[str, ...]
    returncode: int | None
    timed_out: bool
    stdout: bytes
    stderr: bytes
    stdout_truncated: bool
    stderr_truncated: bool
    ok: bool
    violation: str | None


def _coerce_argv(argv: object) -> tuple[str, ...]:
    if not isinstance(argv, (list, tuple)):
        raise TypeError("argv must be a list or tuple of strings")
    if not argv:
        raise ValueError("argv must not be empty")
    for item in argv:
        if not isinstance(item, str):
            raise TypeError("argv items must be strings")
    return tuple(argv)


def _coerce_allowlist(allowlist: object) -> frozenset[tuple[str, ...]]:
    if allowlist is None:
        return frozenset()
    if not isinstance(allowlist, Iterable):
        raise TypeError("allowlist must be an iterable of argv sequences")
    entries: list[tuple[str, ...]] = []
    for entry in allowlist:
        if isinstance(entry, str) or not isinstance(entry, (list, tuple)):
            raise TypeError("allowlist entries must be argv sequences")
        entries.append(_coerce_argv(entry))
    return frozenset(entries)


def _apply_cap(data: bytes, limit: int) -> tuple[bytes, bool]:
    if isinstance(limit, bool) or not isinstance(limit, int) or limit < 0:
        raise ValueError("output byte caps must be non-negative integers")
    raw = bytes(data)
    if len(raw) > limit:
        return raw[:limit], True
    return raw, False


def _validate_limits(timeout_s, max_stdout_bytes, max_stderr_bytes):
    if (isinstance(timeout_s, bool) or not isinstance(timeout_s, (int, float)) or
        not math.isfinite(timeout_s) or timeout_s <= 0):
        raise ValueError("timeout_s must be a finite positive number")
    for limit in (max_stdout_bytes, max_stderr_bytes):
        if isinstance(limit, bool) or not isinstance(limit, int) or limit < 0:
            raise ValueError("output byte caps must be non-negative integers")


def guarded_spawn(
    argv: object,
    *,
    runner: ProcessRunner | None = None,
    allowlist: object = (),
    timeout_s: float = DEFAULT_TIMEOUT_SECONDS,
    max_stdout_bytes: int = DEFAULT_MAX_STDOUT_BYTES,
    max_stderr_bytes: int = DEFAULT_MAX_STDERR_BYTES,
    cwd: str | None = None,
) -> SpawnOutcome:
    """Spawn ``argv`` through an injected runner under exact allowlist + caps.

    Fail-closed order: argv coercion -> runner authorization gate -> exact
    allowlist match -> runner invocation -> cap/violation accounting. With
    ``runner=None`` (the default) this refuses before any process is created;
    with the default empty allowlist every argv is refused even when a runner
    is injected. There is no implicit fallback to a real runner.
    """
    argv_t = _coerce_argv(argv)
    if runner is None:
        raise ExecutionNotAuthorizedError(
            "no process runner injected; spawning is refused by default"
        )
    allowed = _coerce_allowlist(allowlist)
    if argv_t not in allowed:
        raise SpawnAllowlistError(
            "argv is not in the spawn allowlist (exact match required)"
        )
    _validate_limits(timeout_s, max_stdout_bytes, max_stderr_bytes)
    # Preserve old recording runners which do not accept a cwd keyword.
    cwd_kw = {} if cwd is None else {"cwd": cwd}
    raw = runner.run(
        argv_t,
        timeout_s=float(timeout_s),
        max_stdout_bytes=max_stdout_bytes,
        max_stderr_bytes=max_stderr_bytes,
        **cwd_kw,
    )
    if not isinstance(raw, RunnerResult):
        raise TypeError("runner must return a RunnerResult")
    stdout, stdout_truncated = _apply_cap(raw.stdout, max_stdout_bytes)
    stderr, stderr_truncated = _apply_cap(raw.stderr, max_stderr_bytes)
    stdout_truncated = stdout_truncated or raw.stdout_truncated
    stderr_truncated = stderr_truncated or raw.stderr_truncated
    timed_out = bool(raw.timed_out)
    violation: str | None = None
    if timed_out:
        violation = VIOLATION_TIMEOUT
    elif stdout_truncated:
        violation = VIOLATION_STDOUT_CAP
    elif stderr_truncated:
        violation = VIOLATION_STDERR_CAP
    return SpawnOutcome(
        argv=argv_t,
        returncode=raw.returncode,
        timed_out=timed_out,
        stdout=stdout,
        stderr=stderr,
        stdout_truncated=stdout_truncated,
        stderr_truncated=stderr_truncated,
        ok=violation is None,
        violation=violation,
    )


class StdlibProcessRunner:
    """Real stdlib runner.

    Deliberately inconvenient: never a default, never a module-level
    singleton, never an implicit fallback. Production callers must inject it
    explicitly. Uses bounded streaming collection on POSIX, with a private
    process group killed/reaped on timeout, output overflow or collection error.
    This is process containment, not an OS sandbox for hostile executables.
    """

    def run(
        self,
        argv: tuple[str, ...],
        *,
        timeout_s: float,
        max_stdout_bytes: int,
        max_stderr_bytes: int,
        cwd: str | None = None,
    ) -> RunnerResult:
        _validate_limits(timeout_s, max_stdout_bytes, max_stderr_bytes)
        if os.name != "posix":
            raise OSError("bounded pipe collection currently requires POSIX")
        deadline = time.monotonic() + timeout_s
        proc = subprocess.Popen(
            list(argv), stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            stdin=subprocess.DEVNULL, shell=False, start_new_session=True,
            cwd=cwd, bufsize=0,
        )
        buffers = [bytearray(), bytearray()]
        caps = (max_stdout_bytes, max_stderr_bytes)
        truncated = [False, False]
        timed_out = False
        selector = None
        try:
            selector = selectors.DefaultSelector()
            for index, stream in enumerate((proc.stdout, proc.stderr)):
                os.set_blocking(stream.fileno(), False)
                selector.register(stream, selectors.EVENT_READ, index)
            while selector.get_map() or proc.poll() is None:
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    timed_out = True
                    break
                for key, _ in selector.select(min(remaining, 0.05)):
                    try:
                        chunk = os.read(key.fd, 65536)
                    except BlockingIOError:
                        continue
                    if not chunk:
                        selector.unregister(key.fileobj)
                        continue
                    index = key.data
                    available = caps[index] - len(buffers[index])
                    buffers[index].extend(memoryview(chunk)[:available])
                    if len(chunk) > available:
                        truncated[index] = True
                        break
                if any(truncated):
                    break
                # No open pipes may still leave a live child; avoid a busy loop.
                if not selector.get_map() and proc.poll() is None:
                    time.sleep(min(0.01, max(0., deadline-time.monotonic())))
        finally:
            # Kill the group even if its leader exited: descendants may retain
            # the pipes or continue writing files. No unbounded communicate().
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except OSError:
                if proc.poll() is None:
                    proc.kill()
            finally:
                proc.wait()
                if selector is not None:
                    selector.close()
                proc.stdout.close()
                proc.stderr.close()
        return RunnerResult(
            returncode=None if timed_out else proc.returncode,
            stdout=bytes(buffers[0]), stderr=bytes(buffers[1]),
            timed_out=timed_out, stdout_truncated=truncated[0],
            stderr_truncated=truncated[1],
        )


__all__ = [
    "DEFAULT_MAX_STDERR_BYTES",
    "DEFAULT_MAX_STDOUT_BYTES",
    "DEFAULT_TIMEOUT_SECONDS",
    "VIOLATION_STDERR_CAP",
    "VIOLATION_STDOUT_CAP",
    "VIOLATION_TIMEOUT",
    "ProcessRunner",
    "RunnerResult",
    "SpawnAllowlistError",
    "SpawnOutcome",
    "StdlibProcessRunner",
    "guarded_spawn",
]
