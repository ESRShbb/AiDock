"""Preparation-local contracts; existing core/wire contracts remain unchanged."""
from __future__ import annotations

from dataclasses import asdict, dataclass, field
import json
import math
import re
from pathlib import Path
from typing import Any

from aidd_docking.core.artifacts import ArtifactRef, validate_relative_path
from aidd_docking.core.contracts import FailureRecord
from aidd_docking.core.digests import canonical_payload_digest


class PreparationError(ValueError):
    def __init__(self, code: str, message: str, *, stage: str = "inspection", blocked: bool = True):
        super().__init__(message)
        self.code, self.stage, self.blocked = code, stage, blocked


def json_value(value: Any) -> Any:
    """Reject non-JSON types/nonfinite numbers before core's permissive hashing."""
    if value is None or type(value) in (str, bool, int):
        return value
    if type(value) is float and math.isfinite(value):
        return value
    if type(value) is list:
        return [json_value(v) for v in value]
    if type(value) is dict and all(type(k) is str for k in value):
        return {k: json_value(v) for k, v in value.items()}
    raise PreparationError("INVALID_JSON", "Declarations require finite, plain JSON values")


def digest(value: dict) -> str:
    return canonical_payload_digest(json_value(value))


def identifier(value: str) -> None:
    if not isinstance(value, str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_-]{0,127}", value):
        raise PreparationError("INVALID_ID", "Use nonempty letters, digits, underscore or hyphen for IDs")


@dataclass(frozen=True)
class GenerationPolicy:
    conformers: int = 20
    seed: int = 0xF00D
    prune_rms_thresh: float = 0.5
    enforce_chirality: bool = True
    small_ring_torsions: bool = True
    threads: int = 1
    force_field: str = "MMFF94"
    max_iterations: int = 1000

    def __post_init__(self):
        expected = (20, 0xF00D, 0.5, True, True, 1, "MMFF94", 1000)
        values = tuple(asdict(self).values())
        if values != expected or any(type(a) is not type(b) for a, b in zip(values, expected)):
            raise PreparationError("POLICY_CONFLICT", "Only the provisional fixed generation policy is supported")


@dataclass(frozen=True)
class PreparationRequest:
    case_id: str
    job_id: str
    ligand_state_id: str
    receptor: ArtifactRef
    source_intent: str
    output_dir: str
    receptor_state: dict
    ligand_state: dict
    ligand: ArtifactRef | None = None
    smiles: str | None = None
    generation: GenerationPolicy = field(default_factory=GenerationPolicy)
    receptor_plan: dict | None = None
    site_intent: dict | None = None
    original_complex: ArtifactRef | None = None
    connectivity_selection: dict | None = None

    def __post_init__(self):
        for value in (self.case_id, self.job_id, self.ligand_state_id):
            identifier(value)
        if not isinstance(self.receptor, ArtifactRef) or (self.ligand is not None and not isinstance(self.ligand, ArtifactRef)):
            raise PreparationError("INVALID_ARTIFACT", "File inputs must be core ArtifactRef objects")
        validate_relative_path(self.output_dir)
        if (self.ligand is None) == (self.smiles is None):
            raise PreparationError("INPUT_EXCLUSIVITY", "Supply exactly one ligand SDF reference or SMILES")
        if self.smiles is not None and (not isinstance(self.smiles, str) or not self.smiles.strip()):
            raise PreparationError("EMPTY_SMILES", "SMILES must be nonempty")
        if self.source_intent not in ("smiles", "sdf_2d", "sdf_3d_trusted") or (self.source_intent == "smiles") != (self.smiles is not None):
            raise PreparationError("SOURCE_INTENT", "Declare matching smiles, sdf_2d or sdf_3d_trusted intent")
        if type(self.receptor_state) is not dict or type(self.ligand_state) is not dict:
            raise PreparationError("INVALID_STATE", "State declarations must be JSON objects")
        # Defensive copies stop caller mutation from changing an in-flight request.
        for name in ("receptor_state", "ligand_state"):
            object.__setattr__(self, name, json.loads(json.dumps(json_value(getattr(self, name)))))
        if type(self.generation) is not GenerationPolicy:
            raise PreparationError("POLICY_CONFLICT", "Use the fixed GenerationPolicy")
        if self.receptor_plan is not None:
            if type(self.receptor_plan) is not dict:
                raise PreparationError('REPAIR_PLAN', 'Use a versioned JSON repair plan')
            object.__setattr__(self,'receptor_plan',json.loads(json.dumps(json_value(self.receptor_plan))))
        if self.site_intent is not None:
            if type(self.site_intent) is not dict:
                raise PreparationError('SITE_INTENT_INVALID','Use a source-bound site intent')
            object.__setattr__(self,'site_intent',json.loads(json.dumps(json_value(self.site_intent))))

        projected = self.site_intent is not None and 'projection' in self.site_intent.get('preparation', {})
        connected = self.connectivity_selection is not None
        if connected:
            if type(self.connectivity_selection) is not dict or projected or self.site_intent is None:
                raise PreparationError('CONNECTIVITY_SOURCE', 'Connectivity selection requires its site intent and original complex.')
            object.__setattr__(self, 'connectivity_selection', json_value(self.connectivity_selection))
        if (projected or connected) != isinstance(self.original_complex, ArtifactRef):
            raise PreparationError('PROJECTION_SOURCE', 'Projection and original-complex ArtifactRef must be supplied together')
        if connected and self.original_complex.kind != 'original_complex':
            raise PreparationError('CONNECTIVITY_SOURCE', 'Use the bound original complex artifact role.')
        if projected and (self.receptor_plan is None or self.original_complex.kind != 'original_complex'):
            raise PreparationError('PROJECTION_SOURCE', 'Projection requires its site-bound atom plan and original-complex role')

    def to_dict(self):
        payload = {
            "case_id": self.case_id, "job_id": self.job_id, "ligand_state_id": self.ligand_state_id,
            "receptor": self.receptor.to_dict(), "ligand": self.ligand.to_dict() if self.ligand else None,
            "smiles": self.smiles, "source_intent": self.source_intent, "output_dir": self.output_dir,
            "receptor_state": self.receptor_state, "ligand_state": self.ligand_state,
            "generation": asdict(self.generation),
        }
        # Omit the opt-in extension on the strict route to preserve old digests.
        if self.receptor_plan is not None:
            payload['receptor_plan']=self.receptor_plan
        if self.site_intent is not None:
            payload['site_intent']=self.site_intent
        if self.original_complex is not None:
            payload['original_complex']=self.original_complex.to_dict()
        if self.connectivity_selection is not None:
            payload['connectivity_selection'] = self.connectivity_selection
        return json_value(payload)

    @property
    def request_digest(self):
        return digest(self.to_dict())


@dataclass(frozen=True)
class Inspection:
    request_digest: str
    status: str
    failures: tuple[FailureRecord, ...] = ()
    ligand_route: str | None = None
    ligand_record: Any = field(default=None, repr=False)
    receptor_record: Any = field(default=None, repr=False)
    receptor_diagnosis: dict | None = None


@dataclass(frozen=True)
class ReadyPair:
    case_id: str
    job_id: str
    request_digest: str
    artifacts: tuple[ArtifactRef, ...]

    def checked_manifest(self, *, root, site_handoff=None, expected_job=None):
        """Read canonical provenance, or an explicitly requested checked site view."""
        from .workflow import read_checked_manifest
        return read_checked_manifest(self, root, site_handoff=site_handoff, expected_job=expected_job)

    def backend_job(self, *, root: Path, center: tuple[str, str, str] | None = None,
                    box: tuple[str, str, str] | None = None, site=None, reference: ArtifactRef | None = None,
                    output_dir: str, seed: int, seed_source: str, seed_policy: str = "frozen"):
        """Revalidate outputs and return a compatible job, optionally with a site companion."""
        from .workflow import validate_ready_pair
        from aidd_docking.backends.contracts import BackendJob
        from .site import check_site
        validate_ready_pair(self, root)
        if site is not None:
            from .site import SiteDefinition
            if type(site) is not SiteDefinition:
                raise PreparationError('SITE_INVALID','Use SiteDefinition')
            if center is not None or box is not None:
                raise PreparationError('SITE_CONFLICT','Supply site OR legacy center/box, never both')
            center=tuple(str(v) for v in site.center); box=tuple(str(v) for v in site.size)
        elif center is None and box is None:
            raise PreparationError('SITE_REQUIRED','Supply site or explicit center/box; no blind fallback')
        else:
            check_site(center=center,size=box,legacy=True)
        if reference is not None and site is None:
            raise PreparationError('SITE_INVALID','Reference binding requires the new site API')
        paths = {a.kind: a.relative_path for a in self.artifacts}
        validate_relative_path(output_dir)
        prep_dir = str(Path(paths['receptor_pdbqt']).parent)
        if output_dir == prep_dir or output_dir.startswith(prep_dir + "/") or prep_dir.startswith(output_dir + "/"):
            raise PreparationError("OUTPUT_ALIAS", "Docking output must be separate from preparation")
        job = BackendJob(job_id=self.job_id, receptor_pdbqt=paths['receptor_pdbqt'], ligand_pdbqt=paths['ligand_pdbqt'],
                         center_x=center[0], center_y=center[1], center_z=center[2], box_x=box[0], box_y=box[1], box_z=box[2],
                         output_dir=output_dir, seed=seed, seed_source=seed_source, seed_policy=seed_policy)
        from aidd_docking.backends.vina import resolve_seed
        _, resolved_source = resolve_seed(job)
        if seed_source != resolved_source:
            raise PreparationError('SEED_SOURCE', 'Seed provenance must match the existing backend seed policy')
        if site is not None:
            from .workflow import bind_site_handoff
            return bind_site_handoff(self,root,site,job,reference=reference)
        return job


@dataclass(frozen=True)
class PreparationResult:
    request_digest: str
    status: str
    receptor_status: str = "not_attempted"
    ligand_status: str = "not_attempted"
    failures: tuple[FailureRecord, ...] = ()
    failure_stages: tuple[str, ...] = ()
    warnings: tuple[str, ...] = ()
    ready_pair: ReadyPair | None = None
    artifacts: tuple[ArtifactRef, ...] = ()
    attempt_dir: str | None = None
    diagnostics: tuple[ArtifactRef, ...] = ()

    def checked_diagnostics(self, *, root):
        """Read hash-bound failure records; no duplicate provenance fields."""
        from .workflow import read_checked_diagnostics
        return read_checked_diagnostics(self, root)

    def __post_init__(self):
        if self.status not in ("blocked", "failed", "completed"):
            raise ValueError("Invalid preparation result status")
        if self.status == "completed":
            if self.ready_pair is None or (self.receptor_status, self.ligand_status) != ("completed", "completed") or self.failures:
                raise ValueError("Completion requires both checked components")
        elif self.ready_pair is not None or self.artifacts:
            raise ValueError("Failure must expose no ready artifacts")
