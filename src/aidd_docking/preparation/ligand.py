"""Identity and explicit-intent routing adapted from template ligand importers.

Generation primitives originate in scripts/ligand_import_3d.py (repository MIT).
No parent imports, protonation, tautomer selection, UFF or SDF fallback.
"""
from __future__ import annotations

from dataclasses import asdict, dataclass, field
import io
import math
from typing import Any

from aidd_docking.core.authorization import require_execute_authorized
from .contracts import GenerationPolicy, PreparationError
from .stereo import accurate_cip_copy, atom_labels, cip_metadata, ACCURATE_CIP, LEGACY_CIP
from .rings import fixed_ring_metadata

ELEMENTS = frozenset((1, 6, 7, 8, 9, 15, 16, 17, 35, 53))


@dataclass(frozen=True)
class LigandRecord:
    # Atom tuples preserve source order: index, element, charge, total H, CIP.
    atoms: tuple[tuple, ...]
    bonds: tuple[tuple, ...]
    coordinates: tuple[tuple[float, float, float], ...]
    elements: tuple[str, ...]
    stereo: dict
    implicit_h: int
    molecule: Any = field(repr=False, compare=False)
    stereo_method: dict = field(default_factory=dict)
    structural_key: str | None = None
    ring_conformation: dict | None = None

    @property
    def heavy_indices(self):
        return tuple(a[0] for a in self.atoms)

    @property
    def identity(self):
        # Compare heavy-atom sequence, not raw indices (explicit H may be interleaved).
        # Toolkit work belongs to inspect_ligand, including for injected records.
        # Legacy data-only record constructors keep their existing tuple contract;
        # real diagnosis always supplies a structural key and accurate metadata.
        if self.structural_key is None:
            return tuple(a[1:] for a in self.atoms), self.bonds
        return tuple(a[1:4] for a in self.atoms), self.bonds, self.structural_key


def _chem():
    try:
        from rdkit import Chem
        return Chem
    except ImportError as exc:
        raise PreparationError("DEPENDENCY_MISSING", "Install the separately documented RDKit preparation dependency") from exc


def inspect_ligand(data: bytes, intent: str, *, declared_stereo: dict | None = None,
                   declared_stereo_method: str | None = None) -> LigandRecord:
    """Parsing/diagnosis only; never creates coordinates or serializes a molecule.

    A digest-bound caller declaration confirms every perceived stereoelement,
    including stereo perceived from trusted 3D. Missing stereo is never selected.
    """
    Chem = _chem()
    try:
        if intent == "smiles":
            mol = Chem.MolFromSmiles(data.decode('utf-8'))
        else:
            if data.count(b'$$$$') != 1 or data.split(b'$$$$', 1)[1].strip():
                raise PreparationError("SDF_RECORD_COUNT", "Supply exactly one terminated SDF record")
            records = list(Chem.ForwardSDMolSupplier(io.BytesIO(data), sanitize=True, removeHs=False, strictParsing=True))
            mol = records[0] if len(records) == 1 else None
        if mol is None or mol.GetNumAtoms() == 0:
            raise PreparationError("LIGAND_PARSE", "Cannot parse a nonempty supported ligand")
        if len(Chem.GetMolFrags(mol)) != 1:
            raise PreparationError("LIGAND_FRAGMENTS", "Supply one explicit state without disconnected salts/fragments")
        for atom in mol.GetAtoms():
            if atom.GetAtomicNum() not in ELEMENTS or atom.GetIsotope() or atom.GetNumRadicalElectrons():
                raise PreparationError("LIGAND_CHEMISTRY", "Unsupported element, isotope, radical or dummy atom; provide reviewed input")
            if str(atom.GetChiralTag()) not in ('CHI_UNSPECIFIED', 'CHI_TETRAHEDRAL_CW', 'CHI_TETRAHEDRAL_CCW'):
                raise PreparationError("LIGAND_STEREO", "Unsupported stereochemical class")
        ring_conformation = fixed_ring_metadata(mol, intent)
        for stereo in Chem.FindPotentialStereo(mol):
            if str(stereo.type) not in ('Atom_Tetrahedral', 'Bond_Double') or str(stereo.specified) != 'Specified':
                raise PreparationError("LIGAND_STEREO", "Unspecified or unsupported stereochemistry; supply an explicit state")
        if mol.GetStereoGroups():
            raise PreparationError('LIGAND_STEREO', 'Enhanced stereo groups require a separately supported explicit state')
        mol=accurate_cip_copy(mol)
        heavy = [a for a in mol.GetAtoms() if a.GetAtomicNum() != 1]
        if not heavy:
            raise PreparationError("LIGAND_CHEMISTRY", "Ligand must contain a supported heavy atom")
        ordinal = {a.GetIdx(): i for i, a in enumerate(heavy)}
        atoms = tuple((a.GetIdx(), a.GetSymbol(), a.GetFormalCharge(), a.GetTotalNumHs(includeNeighbors=True),
                       a.GetProp('_CIPCode') if a.HasProp('_CIPCode') else '') for a in heavy)
        bonds = []
        stereo = {f'atom:{a[0]}': a[4] for a in atoms if a[4]}
        for bond in mol.GetBonds():
            i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            if i not in ordinal or j not in ordinal:
                continue
            tag = str(bond.GetStereo())
            if tag not in ('STEREONONE', 'STEREOE', 'STEREOZ', 'STEREOCIS', 'STEREOTRANS'):
                raise PreparationError('LIGAND_STEREO', 'Unsupported bond stereochemistry')
            bonds.append((*sorted((ordinal[i], ordinal[j])), str(bond.GetBondType()), tag))
            if tag != 'STEREONONE':
                stereo[f'bond:{min(i,j)}-{max(i,j)}'] = tag
        if declared_stereo is not None:
            # Absent method means the historical declaration contract, NOT a
            # permissive match against whichever R/S algorithm happens to agree.
            method=LEGACY_CIP if declared_stereo_method is None else declared_stereo_method
            labels=atom_labels(mol,method=method)
            declared_view={f'atom:{i}':v for i,v in labels.items()}
            declared_view.update({k:v for k,v in stereo.items() if k.startswith('bond:')})
            if declared_view!=declared_stereo:
                raise PreparationError("STATE_STEREO_MISMATCH", "Input/geometry stereo differs from digest-bound state declaration under its declared algorithm")
        coords = ()
        if intent != 'smiles':
            if intent == 'sdf_2d' and (mol.GetNumConformers() and mol.GetConformer().Is3D()):
                raise PreparationError('SOURCE_INTENT', 'SDF is marked/perceived 3D but declared 2D; clarify intent before regeneration')
            if mol.GetNumConformers() != 1:
                raise PreparationError("LIGAND_COORDINATES", "SDF must contain exactly one conformer")
            coords = tuple(tuple(float(v) for v in mol.GetConformer().GetAtomPosition(i)) for i in range(mol.GetNumAtoms()))
            if not all(math.isfinite(v) for xyz in coords for v in xyz):
                raise PreparationError("LIGAND_COORDINATES", "Coordinates must be finite")
            if intent == 'sdf_3d_trusted':
                for bond in mol.GetBonds():
                    i,j=bond.GetBeginAtomIdx(),bond.GetEndAtomIdx()
                    if sum((coords[i][a]-coords[j][a])**2 for a in range(3)) < 0.01:
                        raise PreparationError('LIGAND_COORDINATES', 'Collapsed bonded-atom coordinates')
                # Rotation/flat Z never changes routing. Reject coincident heavy atoms.
                for k, i in enumerate(ordinal):
                    for j in list(ordinal)[k+1:]:
                        if sum((coords[i][a]-coords[j][a])**2 for a in range(3)) < 0.01:
                            raise PreparationError("LIGAND_COORDINATES", "Collapsed heavy-atom coordinates")
        key=Chem.MolToSmiles(Chem.RemoveHs(Chem.Mol(mol)),isomericSmiles=True,canonical=True)
        return LigandRecord(atoms, tuple(sorted(bonds)), coords, tuple(a.GetSymbol() for a in mol.GetAtoms()),
                            stereo, sum(a.GetNumImplicitHs() + a.GetNumExplicitHs() for a in mol.GetAtoms()), mol, cip_metadata(), key,
                            ring_conformation)
    except PreparationError:
        raise
    except Exception as exc:
        raise PreparationError("LIGAND_PARSE", f"Ligand diagnosis failed: {exc}") from exc


def compare_identity(source: LigandRecord, target: LigandRecord):
    if source.identity != target.identity:
        raise PreparationError("LIGAND_IDENTITY_CHANGED", "Atom order, element, charge, H count, bonding or stereo changed", blocked=False)


def coordinate_error(source: LigandRecord, target: LigandRecord) -> float:
    return max((abs(source.coordinates[i][a] - target.coordinates[j][a])
                for i, j in zip(source.heavy_indices, target.heavy_indices) for a in range(3)), default=0.0)


def choose_conformer(ids, outcomes):
    """Pure selection; preserve every failed/nonconverged optimization outcome."""
    if not ids or len(ids) != len(outcomes) or len(set(ids)) != len(ids):
        raise PreparationError("GENERATION_EMPTY", "Embedding produced no usable conformer/outcome set", blocked=False)
    candidates = [(float(energy), cid) for cid, (status, energy) in zip(ids, outcomes)
                  if status == 0 and math.isfinite(float(energy))]
    if not candidates:
        raise PreparationError("GENERATION_NONCONVERGED", "No converged conformer with finite MMFF94 energy", blocked=False)
    return min(candidates)[1]


class RDKitLigandAdapter:
    """Actual scientific adapter. Construction/import never executes preparation."""
    identity = 'rdkit-etkdgv3-mmff94-v1'

    def prepare(self, record, *, route, policy: GenerationPolicy, authorization):
        require_execute_authorized(authorization)
        Chem = _chem()
        from rdkit.Chem import AllChem
        mol = Chem.Mol(record.molecule)
        before = tuple(record.coordinates[i] for i in record.heavy_indices) if route == 'preserve' else None
        mol = Chem.AddHs(mol, addCoords=(route == 'preserve'))
        provenance = {'adapter': self.identity, 'route': route, 'settings': asdict(policy),
                      'transformations': ['add_missing_hydrogens'], 'optimization': []}
        cid = 0
        if route == 'generate':
            mol.RemoveAllConformers()
            params = AllChem.ETKDGv3()
            params.randomSeed = policy.seed
            params.pruneRmsThresh = policy.prune_rms_thresh
            params.enforceChirality = policy.enforce_chirality
            params.useSmallRingTorsions = policy.small_ring_torsions
            params.numThreads = policy.threads
            ids = list(AllChem.EmbedMultipleConfs(mol, numConfs=policy.conformers, params=params))
            if not AllChem.MMFFHasAllMoleculeParams(mol):
                raise PreparationError('MMFF_PARAMETERS', 'MMFF94 parameters unavailable; no fallback', blocked=False)
            outcomes = list(AllChem.MMFFOptimizeMoleculeConfs(mol, numThreads=1, maxIters=policy.max_iterations, mmffVariant='MMFF94'))
            cid = choose_conformer(ids, outcomes)
            provenance['optimization'] = [
                {'conformer_id': i, 'status': int(s), 'energy': float(e) if math.isfinite(e) else None}
                for i, (s, e) in zip(ids, outcomes)]
            provenance['selected_conformer'] = cid
            provenance['embedded_count'] = len(ids)
            provenance['unproduced_count'] = policy.conformers - len(ids)
            provenance['transformations'] += ['ETKDGv3', 'MMFF94']
        elif route != 'preserve':
            raise PreparationError('SOURCE_INTENT', 'Unknown preparation route')
        if before is not None:
            after = tuple(tuple(mol.GetConformer().GetAtomPosition(i)) for i in record.heavy_indices)
            if before != after:
                raise PreparationError('LIGAND_COORDINATES_CHANGED', 'Hydrogen addition changed supplied heavy coordinates', blocked=False)
        stream = io.StringIO()
        writer = Chem.SDWriter(stream)
        writer.write(mol, confId=cid)
        writer.flush()
        sdf = stream.getvalue().encode('utf-8')
        writer.close()
        return sdf, provenance
