"""Backend wire contract tests (OSS-RIGID-2 round 1, BUILDER).

Pins the ``R2-CONTRACTS-LOCATION-R1`` shapes: field sets, defaults, strict
relative-posix path rules, flags-only argv, and the closed ``parse_status``
value set. Pure in-memory.
"""

from __future__ import annotations

from typing import Any

import pytest

from aidd_docking.backends.contracts import (
    PARSE_STATUS_PARSED,
    SEED_POLICIES,
    BackendCommand,
    BackendJob,
    BackendResult,
)
from aidd_docking.core.artifacts import ArtifactRef

SHA = "e" * 64


def _artifact(**overrides: Any) -> ArtifactRef:
    data: dict[str, Any] = {
        "kind": "vina_config",
        "relative_path": "output/jobs/j1/vina_config.txt",
        "sha256": SHA,
        "size_bytes": 128,
        "media_type": "text/plain",
        "producer": "vina_backend",
        "schema_id": None,
    }
    data.update(overrides)
    return ArtifactRef(**data)


def _command(**overrides: Any) -> BackendCommand:
    data: dict[str, Any] = {
        "config": _artifact(),
        "log_path": "output/jobs/j1/vina.log",
        "out_pdbqt_path": "output/jobs/j1/vina_out.pdbqt",
        "report_path": "output/jobs/j1/vina_result_report.csv",
        "argv": ("--config", "output/jobs/j1/vina_config.txt", "--job-id", "j1"),
        "dry_run": False,
    }
    data.update(overrides)
    return BackendCommand(**data)


def _job(**overrides: Any) -> BackendJob:
    data: dict[str, Any] = {
        "job_id": "j1",
        "receptor_pdbqt": "output/jobs/j1/receptor.pdbqt",
        "ligand_pdbqt": "output/jobs/j1/ligand.pdbqt",
        "center_x": "10.5",
        "center_y": "-20.25",
        "center_z": "3.0",
        "box_x": "22.5",
        "box_y": "22.5",
        "box_z": "22.5",
        "output_dir": "output/jobs/j1",
        "seed": 20260806,
        "seed_source": "docs/HANDOFF.md:RIGID-2 seed provenance (2026-08-06)",
    }
    data.update(overrides)
    return BackendJob(**data)


# ------------------------------------------------------------------ BackendJob


def test_backend_job_field_set_and_defaults() -> None:
    fields = set(BackendJob.__dataclass_fields__)
    assert fields == {
        "job_id",
        "receptor_pdbqt",
        "ligand_pdbqt",
        "center_x",
        "center_y",
        "center_z",
        "box_x",
        "box_y",
        "box_z",
        "output_dir",
        "exhaustiveness",
        "num_modes",
        "cpu",
        "seed",
        "seed_source",
        "seed_policy",
    }
    job = _job()
    assert job.exhaustiveness == 16
    assert job.num_modes == 20
    assert job.cpu == 1
    assert job.seed_policy == "frozen"


def test_backend_job_round_trip() -> None:
    job = _job()
    assert BackendJob.from_dict(job.to_dict()) == job


def test_backend_job_missing_and_unknown_wire_fields_rejected() -> None:
    data = _job().to_dict()
    data.pop("box_z")
    with pytest.raises(ValueError):
        BackendJob.from_dict(data)
    data = _job().to_dict()
    data["engine_binary"] = "must-not-leak"
    with pytest.raises(ValueError):
        BackendJob.from_dict(data)


@pytest.mark.parametrize(
    "bad_path",
    ["/abs/receptor.pdbqt", "C:\\x\\receptor.pdbqt", "../up.pdbqt", "a/../../b", "", "  "],
)
def test_backend_job_rejects_bad_path_fields(bad_path: str) -> None:
    with pytest.raises(ValueError):
        _job(receptor_pdbqt=bad_path)
    with pytest.raises(ValueError):
        _job(output_dir=bad_path)


def test_backend_job_coordinates_are_strings() -> None:
    with pytest.raises(ValueError):
        _job(center_x=10.5)


@pytest.mark.parametrize("bad_seed", [True, 0, -1, "20260806", 20.260806])
def test_backend_job_rejects_bad_seed_type(bad_seed: object) -> None:
    with pytest.raises(ValueError):
        _job(seed=bad_seed)


def test_backend_job_seed_policy_closed_set() -> None:
    assert SEED_POLICIES == ("frozen", "variance")
    with pytest.raises(ValueError):
        _job(seed_policy="phase3")
    with pytest.raises(ValueError):
        _job(seed_policy="")


# -------------------------------------------------------------- BackendCommand


def test_backend_command_round_trip() -> None:
    command = _command()
    assert BackendCommand.from_dict(command.to_dict()) == command


def test_backend_command_argv_must_start_with_flag() -> None:
    """The executable never enters the wire; argv[0] is a flag."""
    with pytest.raises(ValueError):
        _command(argv=("vina", "--config", "x"))
    with pytest.raises(ValueError):
        _command(argv=("bash", "run.sh"))
    with pytest.raises(ValueError):
        _command(argv=())


def test_backend_command_requires_artifact_ref_config() -> None:
    with pytest.raises(ValueError):
        _command(config="vina_config.txt")


def test_backend_command_flag_value_lookup() -> None:
    command = _command()
    assert command.flag_value("--job-id") == "j1"
    assert command.flag_value("--missing") == ""


def test_backend_command_rejects_non_bool_dry_run() -> None:
    with pytest.raises(ValueError):
        _command(dry_run="yes")


# -------------------------------------------------------------- BackendResult


def _result(**overrides: Any) -> BackendResult:
    data: dict[str, Any] = {
        "report": _artifact(kind="vina_result_report", relative_path="r.csv"),
        "parse_status": PARSE_STATUS_PARSED,
        "pose_count": 2,
        "warnings": (),
    }
    data.update(overrides)
    return BackendResult(**data)


def test_backend_result_round_trip() -> None:
    result = _result()
    assert BackendResult.from_dict(result.to_dict()) == result


def test_backend_result_parse_status_closed_set() -> None:
    for bad in ("completed", "docking_completed", "ok", ""):
        with pytest.raises(ValueError):
            _result(parse_status=bad)


def test_backend_result_pose_count_non_negative() -> None:
    with pytest.raises(ValueError):
        _result(pose_count=-1)


def test_backend_result_warnings_items_nonempty() -> None:
    with pytest.raises(ValueError):
        _result(warnings=("",))
    result = _result(warnings=("log unreadable",))
    assert result.warnings == ("log unreadable",)
