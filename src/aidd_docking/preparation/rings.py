"""Describe fixed-ring behavior without using ring topology as an eligibility gate."""
from .contracts import PreparationError

LEGACY_POLICY = 'trusted_3d_orthofused_seven_v1'


def fixed_ring_metadata(mol):
    """Describe the rigid backend model, not ligand or backend acceptance."""
    sizes = sorted(len(ring) for ring in mol.GetRingInfo().AtomRings())
    if not sizes:
        return None
    return {'policy': 'fixed_ring_v2', 'ring_basis': 'RDKit AtomRings',
            'ring_sizes': sizes, 'conformation': 'fixed_input_to_backend',
            'pucker_sampling': False}


def _legacy_ring_metadata(mol, intent):
    """Recompute historical manifest claims only; never gate new inputs."""
    rings = tuple(tuple(r) for r in mol.GetRingInfo().AtomRings())
    bonds = tuple(tuple(r) for r in mol.GetRingInfo().BondRings())
    if any(len(r) >= 8 for r in rings):
        raise PreparationError('LIGAND_MACROCYCLE', 'SSSR rings of eight or more atoms remain unsupported')
    sevens = [i for i, r in enumerate(rings) if len(r) == 7]
    if not sevens:
        return None
    if (intent != 'sdf_3d_trusted' or mol.GetNumConformers() != 1 or
            not mol.GetConformer().Is3D()):
        raise PreparationError('LIGAND_RING_INTENT', 'Seven-ring support requires one supplied trusted 3D conformer; no generation')
    if len(rings) != len(bonds) or any(len(a) != len(b) for a, b in zip(rings, bonds)):
        raise PreparationError('LIGAND_RING_TOPOLOGY', 'Unverified AtomRings/BondRings correspondence')
    records = []
    for i in sevens:
        atoms, edge_ids = set(rings[i]), set(bonds[i])
        fused_atoms, partners = set(), []
        for j, other in enumerate(rings):
            if i == j or not atoms.intersection(other):
                continue
            common = atoms.intersection(other)
            shared = edge_ids.intersection(bonds[j])
            if len(common) != 2 or len(shared) != 1:
                raise PreparationError('LIGAND_RING_TOPOLOGY', 'Seven-ring spiro/bridged or non-orthofused intersection is unsupported')
            bond = mol.GetBondWithIdx(next(iter(shared)))
            if {bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()} != common:
                raise PreparationError('LIGAND_RING_TOPOLOGY', 'Shared ring bond does not bind the shared atoms')
            fused_atoms.update(common)
            if len(other) in (5, 6):
                partners.append(j)
        nonfused_sp3 = sorted(a for a in atoms - fused_atoms
                              if str(mol.GetAtomWithIdx(a).GetHybridization()) == 'SP3')
        if len(partners) < 2 or len(nonfused_sp3) > 2:
            raise PreparationError('LIGAND_RING_TOPOLOGY', 'Each seven-ring requires two distinct five/six-ring fusion partners and at most two non-fused sp3 atoms')
        records.append({'atoms': sorted(atoms), 'bonds': sorted(edge_ids),
                        'fusion_partners': [sorted(rings[j]) for j in partners],
                        'nonfused_sp3_atoms': nonfused_sp3})
    return {'policy': LEGACY_POLICY, 'ring_basis': 'RDKit AtomRings/BondRings', 'rings': records,
            'conformation': 'fixed_supplied_3d', 'pucker_sampling': False,
            'limitation': 'conservative supported subset; not a rigidity theorem or sampled ring ensemble'}


def check_ring_metadata(claimed, expected):
    # Exact JSON shape/types prevent 0==False and unrelated optional claims.
    import json
    if expected is None or json.dumps(claimed, sort_keys=True, allow_nan=False) != json.dumps(expected, sort_keys=True, allow_nan=False):
        raise PreparationError('PAIR_RING_METADATA', 'Fixed-ring claim differs from retained authoritative graph/intent')


def check_retained_ring_metadata(claimed, record, intent):
    if isinstance(claimed, dict) and claimed.get('policy') == LEGACY_POLICY:
        try:
            expected = _legacy_ring_metadata(record.molecule, intent)
        except PreparationError as exc:
            raise PreparationError('PAIR_RING_METADATA', 'Historical fixed-ring claim does not match retained chemistry') from exc
    else:
        expected = record.ring_conformation
    check_ring_metadata(claimed, expected)
