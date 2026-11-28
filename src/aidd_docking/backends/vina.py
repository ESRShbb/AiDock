"""VinaBackend: the only backend adapter in OSS-RIGID-2 round 1.

Pure implementation: config rendering, flags-only command shaping, and the
round-1 minimal result parse. No process is spawned here and no external
binary is probed; the executable is injected by a future runner and never
encoded in this module or on the wire.

Behavior authorities (read-only, mirrored by contract, never imported):
- legacy config key order (``build_vina_config_text``): receptor / ligand /
  blank / center_x..z / blank / size_x..z / blank / out / blank /
  exhaustiveness / num_modes / energy_range / cpu / seed / trailing blank;
- legacy shell flags: ``--config`` / ``--log`` / ``--job-id`` /
  ``--report-out`` plus ``--dry-run`` only when requested;
- legacy seed gate: frozen accepts exactly ``VINA_SEED``; variance is an
  explicit opt-in accepting any positive integer seed and records
  ``phase3_variance_opt_in:<seed>`` as the provenance source.

R2-01 / R2-02: the dead template adapter methods and the nonexistent
``main_internal`` chain are deliberately NOT replicated. Result parsing is
rewritten in-package against the ``RESULT_REPORT_FIELDS`` contract; the
round-1 parse reads ``REMARK VINA RESULT`` lines from the docked PDBQT, and
ligand-import / redocking-RMSD columns are empty placeholders (golden parity
is deferred to the round-3 review).
"""

from __future__ import annotations

import csv
import hashlib
import io
import math
from pathlib import Path, PurePosixPath

from aidd_docking.backends.contracts import (
    PARSE_STATUS_FAILED,
    PARSE_STATUS_PARSED,
    PARSE_STATUS_PARSED_WITH_WARNINGS,
    SEED_POLICY_FROZEN,
    SEED_POLICY_VARIANCE,
    BackendCommand,
    BackendJob,
    BackendResult,
)
from aidd_docking.core.artifacts import ArtifactRef

VINA_SEED = 20260806
VINA_SEED_SOURCE = "docs/HANDOFF.md:RIGID-2 seed provenance (2026-08-06)"
VINA_SEED_POLICY_FROZEN = SEED_POLICY_FROZEN
VINA_SEED_POLICY_VARIANCE = SEED_POLICY_VARIANCE
DEFAULT_ENERGY_RANGE = 3
VINA_GRID_SPACING_ANGSTROM = 0.375


def round_vina_edge(edge):
    """Smallest 3/8 A multiple covering a positive edge, without epsilon shrink.

    Integer ratios avoid a rounded division/ceil at binary boundaries. Grid
    multiples within the supported box range are exactly representable, so
    repeated application cannot add another voxel. This never snaps a center.
    """
    if type(edge) not in (int, float):
        raise ValueError('Vina box edges must be finite positive numbers, not booleans')
    try:
        value = float(edge)
        if not math.isfinite(value) or value <= 0:
            raise ValueError('Vina box edges must be finite and positive')
        numerator, denominator = value.as_integer_ratio()
        voxels = (8*numerator + 3*denominator - 1) // (3*denominator)
        result = voxels * VINA_GRID_SPACING_ANGSTROM
        if not math.isfinite(result):
            raise ValueError('Vina box edge is too large')
        return result
    except OverflowError as exc:
        raise ValueError('Vina box edge is too large') from exc


def require_vina_grid_box(size):
    """Validate a NEW native box; never modify confirmed or retained dimensions."""
    if type(size) not in (list, tuple) or len(size) != 3:
        raise ValueError('Supply three Vina box edges')
    rounded = tuple(round_vina_edge(v) for v in size)
    if max(size) > 30:
        raise ValueError('New native Vina box edges must not exceed 30 A')
    if tuple(size) != rounded:
        raise ValueError('New native Vina box edges must be multiples of 0.375 A; '
                         f'use aligned dimensions such as {rounded}, with the same center')


def native_grid_policy():
    """Fixed supported Vina profile, not user tuning or observed map telemetry."""
    return {'spacing_angstrom': VINA_GRID_SPACING_ANGSTROM, 'force_even_voxels': False}


def validate_native_grid_policy(value):
    if (type(value) is not dict or set(value) != {'spacing_angstrom', 'force_even_voxels'} or
        type(value['spacing_angstrom']) not in (int, float) or
        value['spacing_angstrom'] != VINA_GRID_SPACING_ANGSTROM or value['force_even_voxels'] is not False):
        raise ValueError('Native Vina grid policy must pin spacing 0.375 A and force_even_voxels=False')

CONFIG_FILENAME = "vina_config.txt"
LOG_FILENAME = "vina.log"
OUT_PDBQT_FILENAME = "vina_out.pdbqt"
REPORT_FILENAME = "vina_result_report.csv"

REMARK_RESULT_PREFIX = "REMARK VINA RESULT:"
VARIANCE_SOURCE_TEMPLATE = "phase3_variance_opt_in:{seed}"

# Exact legacy ``RESULT_REPORT_FIELDS`` order (copied by name, none omitted).
RESULT_REPORT_FIELDS: tuple[str, ...] = (
    "job_id",
    "best_affinity",
    "mode_or_rank",
    "affinity_kcal_mol",
    "rmsd_lb",
    "rmsd_ub",
    "num_poses_written",
    "ligand_import_action",
    "ligand_import_status",
    "ligand_import_message",
    "docking_status",
    "source_log",
    "docked_pose_file",
    "parse_status",
    "warning",
    "message",
    "redocking_rmsd_status",
    "top_pose_rmsd",
    "target_id",
    "receptor_conformation_id",
    "ligand_state_id",
    "pose_source_engine",
    "pose_rank",
    "seed",
    "seed_source",
    "config_sha256",
)


def _join_rel(directory: str, filename: str) -> str:
    return str(PurePosixPath(directory) / filename)


def job_output_paths(job: BackendJob) -> tuple[str, str, str, str]:
    """Legacy output names, relative to ``job.output_dir``: config/log/out/report."""
    return (
        _join_rel(job.output_dir, CONFIG_FILENAME),
        _join_rel(job.output_dir, LOG_FILENAME),
        _join_rel(job.output_dir, OUT_PDBQT_FILENAME),
        _join_rel(job.output_dir, REPORT_FILENAME),
    )


def resolve_seed(job: BackendJob) -> tuple[int, str]:
    """Single seed gate for both policies (mirrors the legacy semantics).

    - frozen (default): accepts exactly ``VINA_SEED``; provenance source is
      the frozen handoff note. A missing or wrong seed is refused.
    - variance (explicit opt-in): accepts any positive integer seed and
      derives ``phase3_variance_opt_in:<seed>``.
    - unknown policy: refused.

    The resolved pair is authoritative for config and provenance; the
    declared ``BackendJob.seed_source`` is carried as context and is not
    trusted by the gate.
    """
    if job.seed_policy == SEED_POLICY_FROZEN:
        if job.seed is None:
            raise ValueError(
                f"Vina seed is required; expected frozen seed {VINA_SEED} "
                f"from {VINA_SEED_SOURCE}"
            )
        if job.seed != VINA_SEED:
            raise ValueError(
                f"invalid Vina seed {job.seed!r}; expected frozen seed "
                f"{VINA_SEED} from {VINA_SEED_SOURCE}"
            )
        return VINA_SEED, VINA_SEED_SOURCE
    if job.seed_policy == SEED_POLICY_VARIANCE:
        if job.seed is None or job.seed < 1:
            raise ValueError(
                "variance seed policy requires an explicit positive integer seed"
            )
        return job.seed, VARIANCE_SOURCE_TEMPLATE.format(seed=job.seed)
    raise ValueError(f"unknown seed policy {job.seed_policy!r}")


def render_vina_config(job: BackendJob, *, seed: int) -> str:
    """THE single config renderer; frozen and variance share this code path.

    Emits the legacy key order byte-for-byte (including blank-line grouping
    and the trailing newline). Values are written as given: relative paths
    stay relative and are never resolved to absolute paths here.
    """
    out_pdbqt = _join_rel(job.output_dir, OUT_PDBQT_FILENAME)
    return "\n".join(
        [
            f"receptor = {job.receptor_pdbqt}",
            f"ligand = {job.ligand_pdbqt}",
            "",
            f"center_x = {job.center_x}",
            f"center_y = {job.center_y}",
            f"center_z = {job.center_z}",
            "",
            f"size_x = {job.box_x}",
            f"size_y = {job.box_y}",
            f"size_z = {job.box_z}",
            "",
            f"out = {out_pdbqt}",
            "",
            f"exhaustiveness = {job.exhaustiveness}",
            f"num_modes = {job.num_modes}",
            f"energy_range = {DEFAULT_ENERGY_RANGE}",
            f"cpu = {job.cpu}",
            f"seed = {seed}",
            "",
        ]
    )


def render_native_vina_config(job: BackendJob, *, seed: int) -> str:
    """Reuse the legacy renderer and pin the new native grid, with no even flag.

    render_vina_config remains byte-compatible for historical records and the
    flags-only backend. Native producers must use this fixed profile instead.
    """
    require_vina_grid_box(tuple(float(getattr(job, 'box_'+axis)) for axis in 'xyz'))
    return render_vina_config(job, seed=seed) + f'spacing = {VINA_GRID_SPACING_ANGSTROM}\n'


def _root(base: str | Path | None) -> Path:
    return Path(base) if base is not None else Path.cwd()


def _write_bytes(base: Path, rel_path: str, payload: bytes) -> ArtifactRef:
    target = base / rel_path
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(payload)
    return ArtifactRef(
        kind="backend_output",
        relative_path=rel_path,
        sha256=hashlib.sha256(payload).hexdigest(),
        size_bytes=len(payload),
        media_type="application/octet-stream",
        producer="vina_backend",
    )


def _read_bytes(path: Path) -> bytes | None:
    try:
        return path.read_bytes()
    except OSError:
        return None


class VinaBackend:
    """Backend adapter for AutoDock Vina (round-1 pure implementation)."""

    backend_id = "vina"

    def __init__(self, version: str = "unknown") -> None:
        self._version = version

    def version(self) -> str:
        """Injected version string only; never probes the external binary."""
        return self._version

    def build_config(self, job: BackendJob, *, root: str | Path | None = None) -> ArtifactRef:
        """Render and write the config; returns its digest-bound ArtifactRef."""
        seed, _ = resolve_seed(job)
        config_rel = _join_rel(job.output_dir, CONFIG_FILENAME)
        payload = render_vina_config(job, seed=seed).encode("utf-8")
        return _write_bytes(_root(root), config_rel, payload)

    def build_command(self, job: BackendJob, dry_run: bool) -> BackendCommand:
        """Flags-only argv (config/log/job-id/report-out, plus --dry-run)."""
        config_rel, log_rel, out_rel, report_rel = job_output_paths(job)
        seed, _ = resolve_seed(job)
        payload = render_vina_config(job, seed=seed).encode("utf-8")
        config_ref = ArtifactRef(
            kind="vina_config",
            relative_path=config_rel,
            sha256=hashlib.sha256(payload).hexdigest(),
            size_bytes=len(payload),
            media_type="text/plain",
            producer="vina_backend",
        )
        argv = [
            "--config",
            config_rel,
            "--log",
            log_rel,
            "--job-id",
            job.job_id,
            "--report-out",
            report_rel,
        ]
        if dry_run:
            argv.append("--dry-run")
        return BackendCommand(
            config=config_ref,
            log_path=log_rel,
            out_pdbqt_path=out_rel,
            report_path=report_rel,
            argv=tuple(argv),
            dry_run=bool(dry_run),
        )

    def parse_results(
        self, command: BackendCommand, *, root: str | Path | None = None
    ) -> BackendResult:
        """Round-1 minimal parse (see module docstring for the deferred parts)."""
        base = _root(root)
        warnings: list[str] = []
        failures: list[str] = []

        config_bytes = _read_bytes(base / command.config.relative_path)
        seed_str = ""
        config_sha256 = ""
        if config_bytes is None:
            failures.append(
                f"could not read config for digest: {command.config.relative_path}"
            )
        else:
            config_sha256 = hashlib.sha256(config_bytes).hexdigest()
            for line in config_bytes.decode("utf-8", errors="replace").splitlines():
                stripped = line.strip()
                if stripped.startswith("seed ="):
                    seed_str = stripped.split("=", 1)[1].strip()
                    break
            if not seed_str:
                warnings.append(
                    f"config has no seed entry: {command.config.relative_path}"
                )

        if _read_bytes(base / command.log_path) is None:
            failures.append(f"could not read log: {command.log_path}")

        pose_bytes = _read_bytes(base / command.out_pdbqt_path)
        poses: list[dict[str, str]] = []
        if pose_bytes is None:
            failures.append(
                f"could not read docked pose file: {command.out_pdbqt_path}"
            )
        else:
            poses = _parse_remark_rows(pose_bytes.decode("utf-8", errors="replace"))
            model_count = sum(
                1 for line in pose_bytes.decode("utf-8", errors="replace").splitlines()
                if line.startswith("MODEL")
            )
            if poses and model_count != len(poses):
                warnings.append(
                    f"pose remark count ({len(poses)}) does not match MODEL "
                    f"count ({model_count})"
                )
            if not poses:
                failures.append(
                    f"no {REMARK_RESULT_PREFIX} rows in {command.out_pdbqt_path}"
                )

        if failures:
            parse_status = PARSE_STATUS_FAILED
            docking_status = "docking_failed"
            warnings = failures + warnings
        elif warnings:
            parse_status = PARSE_STATUS_PARSED_WITH_WARNINGS
            docking_status = "docking_completed_with_warnings"
        else:
            parse_status = PARSE_STATUS_PARSED
            docking_status = "docking_completed"

        seed_source = (
            VINA_SEED_SOURCE
            if seed_str == str(VINA_SEED)
            else (VARIANCE_SOURCE_TEMPLATE.format(seed=seed_str) if seed_str else "")
        )
        job_id = command.flag_value("--job-id")
        best_affinity = poses[0]["affinity_kcal_mol"] if poses else ""
        message = (
            f"Vina docking completed; best affinity = "
            f"{best_affinity or 'unknown'} kcal/mol; poses written = {len(poses)}"
            if poses
            else "Vina result parse failed"
        )
        if failures or not poses:
            rows = [
                _failure_row(
                    job_id=job_id,
                    docking_status=docking_status,
                    parse_status=parse_status,
                    warning="; ".join(warnings),
                    message=message,
                    source_log=command.log_path,
                    docked_pose_file=command.out_pdbqt_path,
                )
            ]
        else:
            rows = [
                {
                    "job_id": job_id,
                    "best_affinity": best_affinity,
                    "mode_or_rank": pose["mode_or_rank"],
                    "affinity_kcal_mol": pose["affinity_kcal_mol"],
                    "rmsd_lb": pose["rmsd_lb"],
                    "rmsd_ub": pose["rmsd_ub"],
                    "num_poses_written": str(len(poses)),
                    # Round-1 placeholders: ligand import and redocking RMSD
                    # are NOT computed here (golden parity deferred to round 3).
                    "ligand_import_action": "",
                    "ligand_import_status": "",
                    "ligand_import_message": "",
                    "docking_status": docking_status,
                    "source_log": command.log_path,
                    "docked_pose_file": command.out_pdbqt_path,
                    "parse_status": parse_status,
                    "warning": "; ".join(warnings),
                    "message": message,
                    "redocking_rmsd_status": "",
                    "top_pose_rmsd": "",
                    "target_id": "",
                    "receptor_conformation_id": "",
                    "ligand_state_id": "",
                    "pose_source_engine": "vina",
                    "pose_rank": pose["mode_or_rank"],
                    "seed": seed_str,
                    "seed_source": seed_source,
                    "config_sha256": config_sha256,
                }
                for pose in poses
            ]
        report_rel = command.report_path
        report_payload = _render_report_csv(rows)
        report_ref = _write_bytes(base, report_rel, report_payload)
        return BackendResult(
            report=report_ref,
            parse_status=parse_status,
            pose_count=0 if failures else len(poses),
            warnings=tuple(warnings),
        )


def _parse_remark_rows(text: str) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped.startswith(REMARK_RESULT_PREFIX):
            continue
        parts = stripped[len(REMARK_RESULT_PREFIX):].split()
        if len(parts) < 3:
            continue
        try:
            affinity = float(parts[0])
            float(parts[1])
            float(parts[2])
        except ValueError:
            continue
        rows.append(
            {
                "mode_or_rank": str(len(rows) + 1),
                "affinity_kcal_mol": f"{affinity:.2f}",
                "rmsd_lb": parts[1],
                "rmsd_ub": parts[2],
            }
        )
    return rows

def _failure_row(
    *,
    job_id: str,
    docking_status: str,
    parse_status: str,
    warning: str,
    message: str,
    source_log: str,
    docked_pose_file: str,
) -> dict[str, str]:
    row = {field: "" for field in RESULT_REPORT_FIELDS}
    row.update(
        {
            "job_id": job_id,
            "num_poses_written": "0",
            "docking_status": docking_status,
            "source_log": source_log,
            "docked_pose_file": docked_pose_file,
            "parse_status": parse_status,
            "warning": warning,
            "message": message,
            "pose_source_engine": "vina",
        }
    )
    return row


def _render_report_csv(rows: list[dict[str, str]]) -> bytes:
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(RESULT_REPORT_FIELDS)
    for row in rows:
        writer.writerow([row.get(field, "") for field in RESULT_REPORT_FIELDS])
    return buffer.getvalue().encode("utf-8")


__all__ = [
    "CONFIG_FILENAME",
    "DEFAULT_ENERGY_RANGE",
    "LOG_FILENAME",
    "OUT_PDBQT_FILENAME",
    "REPORT_FILENAME",
    "RESULT_REPORT_FIELDS",
    "VINA_SEED",
    "VINA_SEED_SOURCE",
    "VINA_SEED_POLICY_FROZEN",
    "VINA_SEED_POLICY_VARIANCE",
    "VinaBackend",
    "job_output_paths",
    "render_vina_config",
    "resolve_seed",
]
