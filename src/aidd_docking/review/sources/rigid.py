"""RigidPoseSourceAdapter: Rigid execution results to verified bundles.

Planner rounds §10.3.1. This is the only pose source in this round, and it is
deliberately unable to paper over a weak result:

* a ``blocked`` or ``failed`` result never yields a bundle
* ``pose_count < 1`` never yields a bundle
* a required artifact kind that neither the result nor the caller supplies is
  a refusal, not a placeholder file
* ``source_result_digest`` is computed over the real result document

Engine-native artifact kinds (``docking_poses``, ``receptor_input``,
``ligand_input`` and friends) are PDBQT-era records. They are not renamed into
bundle kinds, and no chemistry conversion happens here: a caller that cannot
supply an existing ``one_pose_sdf`` file is refused. The adapter reads
``core.contracts`` only and never imports the engine layer.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Mapping, Sequence

from aidd_docking.core.artifacts import ArtifactRef
from aidd_docking.core.attestation import attest_bundle
from aidd_docking.core.contracts import EngineId, ExecutionResult, ResultStatus
from aidd_docking.core.digests import canonical_payload_digest
from aidd_docking.core.errors import StrictContractError
from aidd_docking.review.bundle import verify_bundle, write_bundle_file
from aidd_docking.review.contracts import (
    ALLOWED_ARTIFACT_KINDS,
    BUNDLE_SCHEMA_VERSION,
    OPTIONAL_ARTIFACT_KINDS,
    REQUIRED_ARTIFACT_KINDS,
    ReviewArtifactBundle,
)

RIGID_SOURCE_ENGINE_ID = EngineId.RIGID.value

REFUSED_RESULT_STATUSES = (ResultStatus.BLOCKED, ResultStatus.FAILED)

#: Recorded when the source result carries no provenance and the caller named
#: no API version. A result that never recorded one leaves this stated rather
#: than filled with a plausible-looking version string.
ENGINE_API_VERSION_UNRECORDED = "unrecorded-by-source-result"

_BUNDLE_KIND_ORDER: tuple[str, ...] = REQUIRED_ARTIFACT_KINDS + OPTIONAL_ARTIFACT_KINDS


def _require_mapping(data: object, label: str) -> Mapping[str, Any]:
    if not isinstance(data, Mapping):
        raise StrictContractError(f"{label} must be an object")
    return data


class RigidPoseSourceAdapter:
    """Turns one pose of a Rigid ``ExecutionResult`` into a verified bundle.

    ``engine_api_version`` is only consulted for results that carry no
    ``ExecutionProvenance``; when provenance exists its recorded API version
    wins, because that is the value the run actually produced.
    """

    def __init__(self, *, engine_api_version: str | None = None) -> None:
        if engine_api_version is not None and (
            not isinstance(engine_api_version, str) or not engine_api_version.strip()
        ):
            raise StrictContractError(
                "engine_api_version must be a non-empty string when provided"
            )
        self.engine_api_version = engine_api_version

    # ------------------------------------------------------------- public API

    def produce_bundle(
        self,
        *,
        result: ExecutionResult,
        root_dir: str | Path,
        pose_id: str,
        extras: Sequence[ArtifactRef] | None = None,
        protocol_provenance: Mapping[str, Any] | None = None,
        environment_provenance: Mapping[str, Any] | None = None,
    ) -> ReviewArtifactBundle:
        """Build and fully verify the bundle for one pose of ``result``.

        ``extras`` supplies the bundle-kind artifacts the result itself does
        not carry. The provenance arguments are for callers that hold facts
        the result never recorded; nothing is filled in on their behalf.
        """
        body = self._bundle_body(
            result,
            pose_id=pose_id,
            extras=extras,
            protocol_provenance=protocol_provenance,
            environment_provenance=environment_provenance,
        )
        return verify_bundle(attest_bundle(body), root_dir)

    def write_bundle(
        self,
        *,
        result: ExecutionResult,
        document_path: str | Path,
        root_dir: str | Path,
        pose_id: str,
        extras: Sequence[ArtifactRef] | None = None,
        protocol_provenance: Mapping[str, Any] | None = None,
        environment_provenance: Mapping[str, Any] | None = None,
    ) -> ReviewArtifactBundle:
        """Same as :meth:`produce_bundle`, also writing the bundle document."""
        bundle = self.produce_bundle(
            result=result,
            root_dir=root_dir,
            pose_id=pose_id,
            extras=extras,
            protocol_provenance=protocol_provenance,
            environment_provenance=environment_provenance,
        )
        write_bundle_file(bundle.to_dict(), document_path, root_dir=root_dir)
        return bundle

    # ---------------------------------------------------------------- helpers

    def _bundle_body(
        self,
        result: ExecutionResult,
        *,
        pose_id: str,
        extras: Sequence[ArtifactRef] | None,
        protocol_provenance: Mapping[str, Any] | None,
        environment_provenance: Mapping[str, Any] | None,
    ) -> dict[str, Any]:
        if not isinstance(result, ExecutionResult):
            raise StrictContractError("source result must be an ExecutionResult")
        self._require_reviewable_result(result)

        engine_id = self._source_engine_id(result)
        if engine_id != RIGID_SOURCE_ENGINE_ID:
            raise StrictContractError(
                f"RigidPoseSourceAdapter only accepts {RIGID_SOURCE_ENGINE_ID!r} "
                f"results, got {engine_id!r}"
            )

        if not isinstance(pose_id, str) or not pose_id.strip():
            raise StrictContractError("pose_id must be a non-empty string")

        return {
            "bundle_schema_version": BUNDLE_SCHEMA_VERSION,
            "source_engine_id": engine_id,
            "source_engine_api_version": self._source_engine_api_version(result),
            "source_result_schema_version": result.schema_version,
            "case_id": result.case_id,
            "job_id": result.job_id,
            "pose_id": pose_id,
            "artifacts": [
                item.to_dict() for item in self._bundle_artifacts(result, extras)
            ],
            "protocol_provenance": self._protocol_provenance(
                result, protocol_provenance
            ),
            "environment_provenance": (
                {}
                if environment_provenance is None
                else dict(
                    _require_mapping(environment_provenance, "environment_provenance")
                )
            ),
            "source_result_digest": canonical_payload_digest(result.to_dict()),
        }

    @staticmethod
    def _require_reviewable_result(result: ExecutionResult) -> None:
        if result.status in REFUSED_RESULT_STATUSES:
            raise StrictContractError(
                f"cannot build a review bundle from a {result.status.value} result"
            )
        if result.pose_count < 1:
            raise StrictContractError(
                "cannot build a review bundle from a result without poses"
            )

    @staticmethod
    def _source_engine_id(result: ExecutionResult) -> str:
        engine = result.selected_engine or result.requested_engine
        return engine.value

    def _source_engine_api_version(self, result: ExecutionResult) -> str:
        if result.provenance is not None:
            return result.provenance.engine_api_version
        if self.engine_api_version is not None:
            return self.engine_api_version
        return ENGINE_API_VERSION_UNRECORDED

    @staticmethod
    def _bundle_artifacts(
        result: ExecutionResult, extras: Sequence[ArtifactRef] | None
    ) -> tuple[ArtifactRef, ...]:
        supplied = () if extras is None else extras
        if isinstance(supplied, ArtifactRef) or not isinstance(
            supplied, (list, tuple)
        ):
            raise StrictContractError("extras must be a sequence of ArtifactRef")
        for item in supplied:
            if not isinstance(item, ArtifactRef):
                raise StrictContractError("extras must contain ArtifactRef")

        selected: dict[str, ArtifactRef] = {}
        for artifact in tuple(result.artifacts) + tuple(supplied):
            if artifact.kind not in ALLOWED_ARTIFACT_KINDS:
                # Engine-native kind: recorded by the engine, not a bundle kind.
                continue
            previous = selected.get(artifact.kind)
            if previous is not None and previous != artifact:
                raise StrictContractError(
                    f"conflicting artifacts supplied for kind {artifact.kind!r}"
                )
            selected[artifact.kind] = artifact

        missing = [kind for kind in REQUIRED_ARTIFACT_KINDS if kind not in selected]
        if missing:
            raise StrictContractError(
                "result and extra artifacts do not cover required bundle kinds: "
                f"{', '.join(missing)}"
            )
        return tuple(
            selected[kind] for kind in _BUNDLE_KIND_ORDER if kind in selected
        )

    @staticmethod
    def _protocol_provenance(
        result: ExecutionResult, supplied: Mapping[str, Any] | None
    ) -> dict[str, Any]:
        provenance = result.provenance
        if provenance is None:
            if supplied is None:
                return {}
            return dict(_require_mapping(supplied, "protocol_provenance"))
        if supplied is not None:
            raise StrictContractError(
                "result already carries provenance; protocol_provenance must not "
                "be supplied as a second source of truth"
            )
        # Digests instead of paths: provenance never carries a machine-local
        # location onto the review wire.
        return {
            "engine_id": provenance.engine_id,
            "engine_api_version": provenance.engine_api_version,
            "backend_id": provenance.backend_id,
            "backend_version": provenance.backend_version,
            "seed": provenance.seed,
            "seed_source": provenance.seed_source,
            "seed_policy": provenance.seed_policy,
            "mode": provenance.mode,
            "argv_sha256": provenance.argv_sha256,
            "config_sha256": provenance.config.sha256,
            "receptor_sha256": provenance.receptor.sha256,
            "ligand_sha256": provenance.ligand.sha256,
            "backend_binary_sha256": provenance.backend_binary_sha256,
        }


__all__ = [
    "ENGINE_API_VERSION_UNRECORDED",
    "REFUSED_RESULT_STATUSES",
    "RIGID_SOURCE_ENGINE_ID",
    "RigidPoseSourceAdapter",
]
