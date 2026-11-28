"""Result delivery contracts; importing this module performs no chemistry or IO."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

BOND_DEVIATION_ANGSTROM = 0.25
RECEPTOR_CONTACT_ANGSTROM = 2.2
MAX_SYMMETRY_MATCHES = 4096
MAX_RMSD_HEAVY_ATOMS = 256
MAX_LIGAND_ATOMS = 512
STEREO_DEGENERACY_EPSILON = 1e-6


class ResultDeliveryError(ValueError):
    def __init__(self, code, message, *, stage, evidence=None):
        super().__init__(message)
        self.code = code
        self.stage = stage
        self.evidence = evidence if evidence is not None else {}


@dataclass(frozen=True)
class CommonFrame:
    """Caller-supplied provenance/assumption, never established by short distances.

    Hashes and the pose frame are checked against retained inputs/site records.
    Equal frame names alone are not evidence; both sources must be supplied.
    """
    pose_frame_id: str
    reference_frame_id: str
    pose_frame_source: str
    reference_frame_source: str
    receptor_sha256: str
    reference_sha256: str


@dataclass(frozen=True)
class ResultBundle:
    directory: Path
    provenance: dict
    qc: dict
    failures: tuple[dict, ...]


def check(status, reason, **details):
    if status not in {"pass", "fail", "not_assessed"} or not reason:
        raise ValueError("Every result check needs an explicit status and reason")
    return {"status": status, "reason": reason, **details}


def reduce_checks(checks):
    states = {value["status"] for value in checks.values()}
    return "fail" if "fail" in states else "not_assessed" if "not_assessed" in states else "pass"
