"""Explicit, checked native Vina execution; no probing or execution on import.

Uses the existing renderer, CSV parser and fail-closed process seam. Only POSIX
Vina 1.2.7 is supported initially. No preparation, scientific toolkit or parent
repository runtime is required by this adapter.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
import errno
import hashlib
import json
import math
import os
from pathlib import Path
import re
import stat
import sys
from time import monotonic

from aidd_docking.backends.contracts import BackendCommand, BackendJob, BackendResult
from aidd_docking.backends.vina import (
    VinaBackend, render_native_vina_config, resolve_seed,
    require_vina_grid_box, native_grid_policy,
)
from aidd_docking.core.authorization import require_execute_authorized
from aidd_docking.core.process import (
    DEFAULT_MAX_STDOUT_BYTES, DEFAULT_MAX_STDERR_BYTES,
    SpawnOutcome, StdlibProcessRunner, guarded_spawn,
)
from aidd_docking.preparation.contracts import PreparationError, ReadyPair, digest
from aidd_docking.preparation.meeko_adapter import parse_pdbqt
from aidd_docking.preparation.site import SiteBackendJob
from aidd_docking.preparation.workflow import checked_bytes, read_checked_site_handoff, safe_path

SUPPORTED_VINA_VERSION = "1.2.7"
VERSION_TIMEOUT_SECONDS = 10.0
MAX_TIMEOUT_SECONDS = 1800.0
# PDBQT coordinates have 0.001 A serialization precision. Retain every positive
# raw overrun even when it lies within this fixed serialization tolerance.
BOX_BOUNDARY_TOLERANCE_ANGSTROM = 0.001
BOUNDARY_ARITHMETIC_EPSILON_ANGSTROM = 1e-9
MAX_POSE_BYTES = 16 * 1024 * 1024
NATIVE_RESULTS_DIR = "results"


class NativeVinaError(PreparationError):
    """Typed failure, with in-memory evidence even before a job directory exists."""

    def __init__(self, code, message, *, evidence=None):
        super().__init__(code, message, stage="vina", blocked=False)
        self.evidence = evidence if evidence is not None else {}


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _outcome(outcome):
    return {"argv": list(outcome.argv), "returncode": outcome.returncode,
            "timed_out": outcome.timed_out, "violation": outcome.violation,
            "stdout_truncated": outcome.stdout_truncated,
            "stderr_truncated": outcome.stderr_truncated,
            "stdout_bytes": len(outcome.stdout), "stderr_bytes": len(outcome.stderr),
            "stdout_sha256": _sha(outcome.stdout), "stderr_sha256": _sha(outcome.stderr)}


@dataclass(frozen=True)
class VinaExecutable:
    requested_path: str
    path: str
    sha256: str
    version: str
    probe: SpawnOutcome

    def to_dict(self):
        return {"requested_path": self.requested_path, "path": self.path,
                "sha256": self.sha256, "version": self.version,
                "probe": _outcome(self.probe),
                "version_stdout": self.probe.stdout.decode("utf-8", errors="replace"),
                "version_stderr": self.probe.stderr.decode("utf-8", errors="replace"),
                "version_stdout_hex": self.probe.stdout.hex(), "version_stderr_hex": self.probe.stderr.hex()}


def _executable_hash(path):
    if not path.is_file() or not os.access(path, os.X_OK):
        raise NativeVinaError("VINA_NOT_FOUND", "Vina must be a regular executable file")
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(65536), b""):
            result.update(chunk)
    return result.hexdigest()


def _recheck_executable(executable):
    try:
        if (Path(executable.requested_path).resolve(strict=True) != Path(executable.path) or
            _executable_hash(Path(executable.path)) != executable.sha256):
            raise NativeVinaError("INPUT_CHANGED", "Executable path or bytes changed after resolution/probe")
    except (OSError, NativeVinaError) as exc:
        raise NativeVinaError("INPUT_CHANGED", f"Executable became unavailable: {exc}") from exc


def resolve_vina_executable(path=None, *, authorization=None):
    """Authorized version probe, never called implicitly at import/construction.

    Explicit paths take priority. PATH search considers only absolute entries,
    never empty/current-directory entries. The resolved binary is hash-bound;
    symlink retargeting and byte changes are rechecked before each docking spawn.
    """
    require_execute_authorized(authorization)
    candidate = None
    if path is not None:
        candidate = Path(path).absolute()
    else:
        for directory in os.get_exec_path():
            if directory and Path(directory).is_absolute():
                option = Path(directory) / "vina"
                if option.is_file() and os.access(option, os.X_OK):
                    candidate = option
                    break
    if candidate is None:
        raise NativeVinaError("VINA_NOT_FOUND", "Supply an installed executable or an absolute PATH entry; no installation attempted")
    try:
        resolved = candidate.resolve(strict=True)
        sha256 = _executable_hash(resolved)
    except OSError as exc:
        raise NativeVinaError("VINA_NOT_FOUND", str(exc)) from exc
    argv = (str(resolved), "--version")
    try:
        probe = guarded_spawn(argv, runner=StdlibProcessRunner(), allowlist=(argv,),
                              timeout_s=VERSION_TIMEOUT_SECONDS,
                              max_stdout_bytes=65536, max_stderr_bytes=65536)
    except OSError as exc:
        raise NativeVinaError("VINA_NOT_FOUND", str(exc), evidence={"argv": list(argv), "probe_spawn_attempts": 1,
                              "binary_path": str(resolved), "binary_sha256": sha256}) from exc
    evidence = {"probe": _outcome(probe), "stdout": probe.stdout.decode("utf-8", errors="replace"),
                "stderr": probe.stderr.decode("utf-8", errors="replace"), "probe_spawn_attempts": 1,
                "stdout_hex": probe.stdout.hex(), "stderr_hex": probe.stderr.hex(),
                "binary_path": str(resolved), "binary_sha256": sha256}
    text = evidence["stdout"] + "\n" + evidence["stderr"]
    if sys.platform=="darwin":
        help_text="Use a trusted macOS build for this machine's architecture; Linux ELF binaries are not macOS executables."
    elif sys.platform.startswith("linux"):
        help_text="Use a trusted Linux build for this machine's architecture; package version metadata alone does not establish the required banner."
    else:
        help_text="This native adapter targets POSIX Vina; use a supported host/build for its OS and architecture."
    release_page="https://github.com/forlilab/AutoDock-Vina/releases/tag/v"+SUPPORTED_VINA_VERSION
    preview=text[:512]
    preview_truncated=len(text)>512
    evidence.update(observed_banner=preview, observed_banner_truncated=preview_truncated,
                    required_version=SUPPORTED_VINA_VERSION, version_assessment="not_validated",
                    probe_output_complete=not (probe.timed_out or probe.violation or probe.stdout_truncated or probe.stderr_truncated),
                    install_help={"platform":sys.platform,"guidance":help_text,"release_page":release_page,
                                  "remediation":"Inspect the captured streams/outcome and correct the executable/environment before another explicit preflight; do not relax limits or automatically retry/fall back.",
                                  "artifact_authentication":"Independently verify artifact origin/checksum; a matching banner is not official-build proof"})
    diagnostic=f"Required Vina {SUPPORTED_VINA_VERSION}; captured preview {preview!r}"+(" [truncated; full bounded streams in evidence]" if preview_truncated else "")
    if probe.timed_out:
        raise NativeVinaError("VINA_TIMEOUT", f"Vina version probe timed out; incomplete output is not a validated version. {diagnostic}. {help_text} See {release_page}.", evidence=evidence)
    if probe.violation or probe.stdout_truncated or probe.stderr_truncated:
        raise NativeVinaError("VINA_OUTPUT_LIMIT", f"Vina version output exceeded its stream cap; incomplete output is not a validated version. {diagnostic}. {help_text} See {release_page}.", evidence=evidence)
    # Inspect every formal product-prefixed declaration in each stream. Never
    # turn a partial stdout marker plus stderr token into a fabricated banner.
    declarations=[]
    pattern=r"\b(?:AutoDock\s+)?Vina\s+(?:(?P<label>version|build)\s+)?(?P<value>[^\s;,]+)"
    for stream in ("stdout","stderr"):
        for match in re.finditer(pattern,evidence[stream],re.IGNORECASE):
            label=match.group("label")
            token=match.group("value")
            if label is None and token.lower() in {"warning:","error:","info:","debug:","notice:"}:
                continue
            # Preserve ordinary delimiters, never strip . / word / + / - build
            # suffixes into an apparently supported numeric version.
            value=token.rstrip(":)]}\"'")
            numeric=re.fullmatch(r"v?(\d+\.\d+\.\d+)",value,re.IGNORECASE)
            declarations.append({"stream":stream,"declaration":match.group(0),"value":value,
                                 "version":numeric.group(1) if numeric else None,
                                 "form":"canonical" if label is None else label.lower()})
    evidence["version_declarations"]=declarations
    canonical=any(d["form"]=="canonical" and d["version"]==SUPPORTED_VINA_VERSION for d in declarations)
    if probe.returncode != 0 or not canonical or any(d["version"]!=SUPPORTED_VINA_VERSION for d in declarations):
        raise NativeVinaError("VINA_VERSION_UNSUPPORTED",
                              f"Expected successful Vina {SUPPORTED_VINA_VERSION} output with no unknown/conflicting version or build declarations. {diagnostic}. {help_text} See {release_page}; verify artifact provenance/checksum independently.",
                              evidence=evidence)
    result = VinaExecutable(str(candidate), str(resolved), sha256, SUPPORTED_VINA_VERSION, probe)
    try:
        _recheck_executable(result)
    except NativeVinaError as exc:
        raise NativeVinaError(exc.code, str(exc), evidence=evidence) from exc
    return result


@dataclass(frozen=True)
class NativeVinaCommand:
    argv: tuple[str, ...]
    config: bytes
    parser_command: BackendCommand


def build_native_command(job, executable):
    """Pure shaping only; execution still requires run_job's checked handoff.

    Fixed sandbox-relative filenames avoid user strings in config path values.
    The original job wire is retained separately, never rewritten on the wire.
    """
    if type(job) is not SiteBackendJob or not isinstance(executable, VinaExecutable):
        raise NativeVinaError("SITE_HANDOFF_INVALID", "Use a site job and a resolved Vina executable")
    base = BackendJob.from_dict(job.to_dict())
    for name in ("center_x", "center_y", "center_z", "box_x", "box_y", "box_z"):
        value = getattr(base, name)
        try:
            valid = not any(c in value for c in "\r\n\x00#=") and math.isfinite(float(value))
        except ValueError:
            valid = False
        if not valid:
            raise NativeVinaError("SITE_HANDOFF_INVALID", "Invalid numeric config value")
    native = replace(base, receptor_pdbqt="receptor.pdbqt", ligand_pdbqt="ligand.pdbqt",
                     output_dir=NATIVE_RESULTS_DIR)
    try:
        require_vina_grid_box(tuple(float(getattr(base, 'box_'+axis)) for axis in 'xyz'))
    except ValueError as exc:
        raise NativeVinaError('VINA_GRID_UNALIGNED', str(exc)) from exc
    seed, source = resolve_seed(native)
    if source != native.seed_source:
        raise NativeVinaError("SITE_HANDOFF_INVALID", "Seed provenance differs")
    command = VinaBackend(executable.version).build_command(native, dry_run=False)
    config = render_native_vina_config(native, seed=seed).encode('utf-8')
    command = replace(command, config=replace(command.config, sha256=_sha(config), size_bytes=len(config)))
    argv = (executable.path, "--config", command.config.relative_path,
            "--out", command.out_pdbqt_path)
    return NativeVinaCommand(argv, config, command)


def _atom_identity(atom):
    return atom.serial, atom.key, atom.residue, atom.element, atom.atom_type, atom.charge


def validate_vina_output(data, ligand_data, job):
    """Strict MODEL/score/identity parse plus separately reported box QC.

    Returns raw positive heavy-atom boundary overruns, including sub-tolerance
    ones. Structure/identity failures raise; valid process output can fail QC.
    No coordinate repair, alignment, RMSD, chemistry conversion or pose retry.
    """
    try:
        expected = parse_pdbqt(ligand_data.decode("ascii"), ligand=True)
        torsion = lambda text: [line.split() for line in text.splitlines()
                                if line.startswith(("ROOT", "ENDROOT", "BRANCH ", "ENDBRANCH ", "TORSDOF "))]
        expected_torsion = torsion(ligand_data.decode("ascii"))
        models = []
        active = None
        for line in data.decode("ascii").splitlines():
            if line.startswith("MODEL"):
                match = re.fullmatch(r"MODEL\s+([1-9][0-9]*)\s*", line)
                if active is not None or not match or int(match[1]) != len(models)+1:
                    raise ValueError("Nested, malformed, duplicate or nonsequential MODEL")
                active = []
            elif line.strip() == "ENDMDL":
                if active is None:
                    raise ValueError("Unmatched ENDMDL")
                models.append("\n".join(active)+"\n")
                active = None
            elif active is not None:
                active.append(line)
            elif line.strip():
                raise ValueError("Record outside MODEL/ENDMDL")
        if active is not None or not 1 <= len(models) <= min(20, job.num_modes):
            raise ValueError("Require complete MODEL/ENDMDL blocks and 1..num_modes (maximum 20) poses")
        center = tuple(float(getattr(job, "center_"+axis)) for axis in "xyz")
        size = tuple(float(getattr(job, "box_"+axis)) for axis in "xyz")
        poses = []
        violations = []
        for rank, model in enumerate(models, 1):
            scores = [line[len("REMARK VINA RESULT:"):].split() for line in model.splitlines()
                      if line.startswith("REMARK VINA RESULT:")]
            if len(scores) != 1 or len(scores[0]) != 3 or not all(math.isfinite(float(v)) for v in scores[0]):
                raise ValueError(f"Model {rank} needs exactly one finite score and two finite RMSD bounds")
            atoms = parse_pdbqt(model, ligand=True)
            if (set(atoms) != set(expected) or torsion(model) != expected_torsion or
                any(_atom_identity(atom) != _atom_identity(expected[serial]) for serial, atom in atoms.items())):
                raise ValueError(f"Model {rank} atom identity/count/type/charge or torsion records differ from input")
            for serial, atom in atoms.items():
                if atom.element == "H":
                    continue
                overrun = [abs(atom.xyz[i]-center[i])-size[i]/2 for i in range(3)]
                if max(overrun) > 0:
                    violations.append({"model": rank, "atom_serial": serial, "xyz": list(atom.xyz),
                                       "raw_axis_overrun_angstrom": overrun,
                                       "exceeds_tolerance": max(overrun) > BOX_BOUNDARY_TOLERANCE_ANGSTROM+BOUNDARY_ARITHMETIC_EPSILON_ANGSTROM})
            poses.append({"model": rank, "atom_count": len(atoms), "affinity_kcal_mol": float(scores[0][0]),
                          "rmsd_lb": float(scores[0][1]), "rmsd_ub": float(scores[0][2])})
        return {"schema_id": "aidd-native-vina-qc-v1", "structure_valid": True,
                "ok": not any(v["exceeds_tolerance"] for v in violations),
                "pose_count": len(poses), "poses": poses,
                "box_boundary_tolerance_angstrom": BOX_BOUNDARY_TOLERANCE_ANGSTROM,
                "boundary_arithmetic_epsilon_angstrom": BOUNDARY_ARITHMETIC_EPSILON_ANGSTROM,
                "raw_boundary_violations": violations,
                "scope": "MODEL/score/atom identity/finite coordinates/heavy-atom box QC only; no chemical or method acceptance"}
    except (ValueError, TypeError, IndexError, KeyError) as exc:
        raise NativeVinaError("VINA_OUTPUT_INVALID", str(exc)) from exc


@dataclass(frozen=True)
class NativeVinaResult:
    job_directory: Path
    execution_record: dict
    qc: dict
    backend_result: BackendResult


def _json(data):
    return (json.dumps(data, sort_keys=True, indent=2, allow_nan=False)+"\n").encode("utf-8")


def _output_path(root, relative):
    if not isinstance(relative, str) or any(ord(c) < 32 or ord(c) == 127 for c in relative):
        raise NativeVinaError("VINA_PATH_INVALID", "Output paths must contain no control characters")
    try:
        return safe_path(root, relative)
    except PreparationError as exc:
        raise NativeVinaError("VINA_PATH_INVALID", str(exc)) from exc


class NativeVinaRunner:
    """One explicit, serial docking spawn; never retries or falls back.

    root resolves preparation artifacts. output_root resolves the unchanged
    job.output_dir (defaults to root); its parent must exist. expected_job is a
    mandatory caller-trusted request, retained independently of the companion.
    No type, self digest, or object-identity check can authenticate that trust.
    """

    def __init__(self, *, timeout_s=MAX_TIMEOUT_SECONDS,
                 max_stdout_bytes=DEFAULT_MAX_STDOUT_BYTES,
                 max_stderr_bytes=DEFAULT_MAX_STDERR_BYTES):
        self.timeout_s = timeout_s
        self.max_stdout_bytes = max_stdout_bytes
        self.max_stderr_bytes = max_stderr_bytes

    def run_job(self, job, *, pair, root, expected_job, authorization=None,
                executable=None, output_root=None):
        started = monotonic()
        require_execute_authorized(authorization)
        if (isinstance(self.timeout_s, bool) or not isinstance(self.timeout_s, (int, float)) or
            not math.isfinite(self.timeout_s) or not 0 < self.timeout_s <= MAX_TIMEOUT_SECONDS):
            raise NativeVinaError("VINA_POLICY_INVALID", "Timeout must be finite, positive and at most 1800 seconds")
        for limit in (self.max_stdout_bytes, self.max_stderr_bytes):
            if isinstance(limit, bool) or not isinstance(limit, int) or not 0 <= limit <= 16*1024*1024:
                raise NativeVinaError("VINA_POLICY_INVALID", "Stream limits must be integers from 0 to 16 MiB")
        if type(job) is not SiteBackendJob or not isinstance(pair, ReadyPair) or not isinstance(expected_job, BackendJob):
            raise NativeVinaError("SITE_HANDOFF_INVALID", "Require a site job, ReadyPair and independently trusted expected_job")
        try:
            base = Path(root).resolve(strict=True)
            output_base = Path(output_root).resolve(strict=True) if output_root is not None else base
            if not base.is_dir() or not output_base.is_dir():
                raise ValueError("Input/output roots must be existing directories")
        except (OSError, ValueError, TypeError) as exc:
            raise NativeVinaError("VINA_PATH_INVALID", str(exc)) from exc
        record = {"schema_id": "aidd-native-vina-execution-v1", "job": job.to_dict(),
                  "expected_job": expected_job.to_dict(), "input_root": str(base), "output_root": str(output_base),
                  "timeout_seconds": self.timeout_s, "max_stdout_bytes": self.max_stdout_bytes,
                  "max_stderr_bytes": self.max_stderr_bytes, "probe_spawn_attempts": 0,
                  "docking_spawn_attempts": 0, "process_completed": False, "output_qc_pass": False,
                  "status": "checking", "trust": "expected_job supplied independently by caller; self hashes are not authentication"}
        record['grid_policy'] = native_grid_policy()
        refs = {a.kind: a for a in pair.artifacts}

        def finalize_record():
            # End before serialization/persistence or delivery of exception evidence.
            # A monotonic interval includes setup/probe/spawn/QC, not just child time.
            record["wall_seconds"] = monotonic() - started

        def fail_record(exc):
            code = getattr(exc, "code", "VINA_IO_ERROR")
            record.update(status="failed", failure={"code": code, "message": str(exc)})
            finalize_record()
            return NativeVinaError(code, str(exc), evidence=record)

        def inputs():
            try:
                companion = read_checked_site_handoff(pair, base, job.site_record, expected_job=expected_job)
                if digest(job.to_dict()) != digest(companion["backend_job"]):
                    raise NativeVinaError("SITE_HANDOFF_INVALID", "Actual site job differs from checked companion")
                return companion, {name: checked_bytes(refs[name+"_pdbqt"], base) for name in ("receptor", "ligand")}
            except PreparationError as exc:
                if exc.code in {"ARTIFACT_CHANGED", "ARTIFACT_MISSING", "PATH_SYMLINK", "PATH_ESCAPE"}:
                    raise NativeVinaError("INPUT_CHANGED", str(exc)) from exc
                raise
            except (ValueError, TypeError, AttributeError) as exc:
                raise NativeVinaError("SITE_HANDOFF_INVALID", f"Malformed site companion: {exc}") from exc

        try:
            try:
                require_vina_grid_box(tuple(float(getattr(job, 'box_'+axis)) for axis in 'xyz'))
            except ValueError as exc:
                raise NativeVinaError('VINA_GRID_UNALIGNED', str(exc)) from exc
            companion, snapshots = inputs()
            directory = _output_path(output_base, job.output_dir)
            if directory.exists():
                raise NativeVinaError("JOB_DIR_EXISTS", "Use a fresh job directory; existing attempts are never overwritten")
            if not directory.parent.is_dir():
                raise NativeVinaError("VINA_PATH_INVALID", "Job parent must already exist; only the exclusive job directory is created")
            for artifact in pair.artifacts:
                path = safe_path(base, artifact.relative_path)
                if path == directory or path.is_relative_to(directory) or directory.is_relative_to(path):
                    raise NativeVinaError("VINA_PATH_INVALID", "Output aliases preparation inputs")
            try:
                info = resolve_vina_executable(executable, authorization=authorization)
            except NativeVinaError as exc:
                record.update(probe_spawn_attempts=exc.evidence.get("probe_spawn_attempts", 0),
                              probe_failure=exc.evidence)
                raise
            record.update(executable=info.to_dict(), probe_spawn_attempts=1)
            command = build_native_command(job, info)
            # Probe is executable code: recheck original provenance/bytes after it.
            _, after_probe = inputs()
            if after_probe != snapshots:
                raise NativeVinaError("INPUT_CHANGED", "Inputs changed during probe")
            _recheck_executable(info)
            # Version probing is executable code too: a path validated before
            # it must not be used to create directories without another check.
            directory = _output_path(output_base, job.output_dir)
            if not directory.parent.is_dir():
                raise NativeVinaError("VINA_PATH_INVALID", "Output parent changed during probe")
            try:
                directory.mkdir(mode=0o700)
            except FileExistsError as exc:
                raise NativeVinaError("JOB_DIR_EXISTS", "Job directory appeared during setup") from exc
            identity = (directory.stat().st_dev, directory.stat().st_ino)
            results = directory / NATIVE_RESULTS_DIR
            results.mkdir(mode=0o700)
            results_identity = (results.stat().st_dev, results.stat().st_ino)
        except (PreparationError, OSError, ValueError) as exc:
            # No safe evidence writer exists yet; retain the finalized record in memory.
            raise fail_record(exc) from exc

        def guard():
            current = _output_path(output_base, job.output_dir)
            result_path = _output_path(output_base, job.output_dir+"/"+NATIVE_RESULTS_DIR)
            for path, expected in ((current, identity), (result_path, results_identity)):
                value = path.stat()
                if not stat.S_ISDIR(value.st_mode) or (value.st_dev, value.st_ino) != expected:
                    raise NativeVinaError("VINA_PATH_INVALID", "Job directory identity changed")

        def write(relative, data):
            guard()
            target = _output_path(directory, relative)
            try:
                fd = os.open(target, os.O_WRONLY | os.O_CREAT | os.O_EXCL | os.O_NOFOLLOW, 0o600)
                with os.fdopen(fd, "wb") as stream:
                    stream.write(data)
            except OSError as exc:
                raise NativeVinaError("VINA_PATH_INVALID", f"Cannot create exclusive evidence file: {relative}: {exc}") from exc

        def read_regular(relative, limit, *, pose_output=False):
            guard()
            if pose_output and (directory / relative).is_symlink():
                raise NativeVinaError("VINA_OUTPUT_INVALID", "Pose output must not be a symlink")
            target = _output_path(directory, relative)
            try:
                fd = os.open(target, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK)
            except OSError as exc:
                # O_NOFOLLOW also refuses a leaf replaced after the path check.
                # Keep input/config and genuine storage failures in their existing taxonomy.
                if pose_output and exc.errno == errno.ELOOP:
                    raise NativeVinaError("VINA_OUTPUT_INVALID", "Pose output must not be a symlink") from exc
                raise
            try:
                # Inspect the descriptor before constructing a file wrapper:
                # fdopen(directory) can raise before its context is entered.
                value = os.fstat(fd)
                if not stat.S_ISREG(value.st_mode) or value.st_nlink != 1 or value.st_size > limit:
                    raise NativeVinaError("VINA_OUTPUT_INVALID", "Output must be a single regular file within the size bound")
                data = bytearray()
                while len(data) <= limit:
                    chunk = os.read(fd, min(65536, limit+1-len(data)))
                    if not chunk:
                        break
                    data.extend(chunk)
            finally:
                os.close(fd)
            if len(data) > limit:
                raise NativeVinaError("VINA_OUTPUT_INVALID", "File grew beyond its size bound")
            return bytes(data)

        try:
            write("site_handoff.json", _json(companion))
            write("expected_job.json", _json(expected_job.to_dict()))
            for name, data in snapshots.items():
                write(name+".pdbqt", data)
            write(command.parser_command.config.relative_path, command.config)
            write("version.stdout", info.probe.stdout)
            write("version.stderr", info.probe.stderr)
            record.update(argv=list(command.argv), cwd=str(directory), config_sha256=_sha(command.config),
                          site_handoff_digest=companion["self_digest"],
                          inputs={name: {"artifact": refs[name+"_pdbqt"].to_dict(), "snapshot": name+".pdbqt",
                                         "sha256": _sha(data)} for name, data in snapshots.items()})
            # Last checks immediately before the only docking spawn.
            inputs()
            _recheck_executable(info)
            for name, data in snapshots.items():
                if read_regular(name+".pdbqt", len(data)) != data:
                    raise NativeVinaError("INPUT_CHANGED", "Sandbox input snapshot changed")
            if read_regular(command.parser_command.config.relative_path, len(command.config)) != command.config:
                raise NativeVinaError("INPUT_CHANGED", "Sandbox config changed")
            _output_path(directory, command.parser_command.out_pdbqt_path)
            if (directory/command.parser_command.out_pdbqt_path).exists():
                raise NativeVinaError("VINA_PATH_INVALID", "Native pose output must not already exist")
            record["docking_spawn_attempts"] = 1
            outcome = guarded_spawn(command.argv, runner=StdlibProcessRunner(), allowlist=(command.argv,),
                                    timeout_s=self.timeout_s, max_stdout_bytes=self.max_stdout_bytes,
                                    max_stderr_bytes=self.max_stderr_bytes, cwd=str(directory))
            record["spawn"] = _outcome(outcome)
            record["process_completed"] = outcome.violation is None and outcome.returncode == 0
            write("stdout.bin", outcome.stdout)
            write("stderr.bin", outcome.stderr)
            write(command.parser_command.log_path, outcome.stdout+b"\n[stderr]\n"+outcome.stderr)
            if outcome.timed_out:
                raise NativeVinaError("VINA_TIMEOUT", "Vina docking timed out; no retry")
            if outcome.violation:
                raise NativeVinaError("VINA_OUTPUT_LIMIT", "Vina stream cap reached; process group terminated")
            if outcome.returncode != 0:
                raise NativeVinaError("VINA_NONZERO_EXIT", f"Vina exited {outcome.returncode}; no retry")
            # Recheck paths/snapshots after execution too; parsing never follows
            # executable-created symlinks or silently accepts rewritten inputs.
            inputs()
            for name, data in snapshots.items():
                if read_regular(name+".pdbqt", len(data)) != data:
                    raise NativeVinaError("INPUT_CHANGED", "Vina modified an input snapshot")
            if read_regular(command.parser_command.config.relative_path, len(command.config)) != command.config:
                raise NativeVinaError("INPUT_CHANGED", "Vina modified its config")
            try:
                pose_data = read_regular(command.parser_command.out_pdbqt_path, MAX_POSE_BYTES, pose_output=True)
            except FileNotFoundError as exc:
                raise NativeVinaError("VINA_OUTPUT_MISSING", "Successful exit produced no pose file") from exc
            record["pose_sha256"] = _sha(pose_data)
            try:
                qc = validate_vina_output(pose_data, snapshots["ligand"], job)
            except NativeVinaError as exc:
                qc = {"schema_id": "aidd-native-vina-qc-v1", "ok": False,
                      "structure_valid": False, "pose_count": None,
                      "failure": {"code": exc.code, "message": str(exc)}}
                write("qc.json", _json(qc))
                record["qc"] = qc
                raise
            write("qc.json", _json(qc))
            record["qc"] = qc
            record["output_qc_pass"] = qc["ok"]
            if not qc["ok"]:
                raise NativeVinaError("VINA_OUTPUT_INVALID", "Pose structure parsed, but heavy-atom box QC failed")
            # Reuse the established CSV parser only after stronger output checks.
            # Reserve its destination before allowing the legacy writer to write.
            write(command.parser_command.report_path, b"")
            backend_result = VinaBackend(info.version).parse_results(command.parser_command, root=directory)
            record.update(csv_parse_status=backend_result.parse_status,
                          csv_warnings=list(backend_result.warnings))
            if (backend_result.parse_status not in {"parsed", "parsed_with_warnings"} or
                backend_result.pose_count != qc["pose_count"]):
                raise NativeVinaError("VINA_OUTPUT_INVALID", "Checked poses and existing CSV parser disagree")
            record.update(status="completed", pose_sha256=_sha(pose_data),
                          report_sha256=_sha(read_regular(command.parser_command.report_path, MAX_POSE_BYTES)))
            finalize_record()
            write("execution.json", _json(record))
            return NativeVinaResult(directory, record, qc, backend_result)
        except (PreparationError, OSError, ValueError) as exc:
            failure = fail_record(exc)
            try:
                write("execution.json", _json(record))
            except (PreparationError, OSError) as evidence_error:
                record["evidence_write_error"] = str(evidence_error)
            raise failure from exc


__all__ = ["SUPPORTED_VINA_VERSION", "BOX_BOUNDARY_TOLERANCE_ANGSTROM", "NativeVinaError",
           "VinaExecutable", "NativeVinaCommand", "NativeVinaResult", "resolve_vina_executable",
           "build_native_command", "validate_vina_output", "NativeVinaRunner"]
