"""Replayable graph and PDBQT checks for the pinned Meeko disulfide route."""
import json
import math

from aidd_docking.core.digests import sha256_bytes
from ._keys import residue_key
from .contracts import PreparationError

NATIVE_ARTIFACT = 'native_receptor_json'
_NOTE = 'Explicit disulfides retained in the Meeko polymer graph. PDBQT reports atom types and partial charges.'


def _near(a, b):
    return len(a) == len(b) == 3 and max(abs(x-y) for x, y in zip(a, b)) <= 0.001000001


def _graph_site(Chem, monomer, site, partner):
    names = monomer['atom_name']
    mapping = {int(i): names[j] for i, j in monomer['molsetup_mapidx'].items()}
    (padded,) = Chem.JSONToMols(monomer['padded_mol'])
    conf = padded.GetConformer()
    (index,) = (i for i, name in mapping.items() if name == 'SG')
    sg = padded.GetAtomWithIdx(index)
    if sg.GetAtomicNum() != 16 or not _near(list(conf.GetAtomPosition(index)), site):
        raise ValueError('Native SG identity or position differs')
    neighbors = sg.GetNeighbors()
    (other,) = (a.GetIdx() for a in neighbors if a.GetAtomicNum() == 16)
    (carbon,) = (a.GetIdx() for a in neighbors if a.GetAtomicNum() == 6)
    if (len(neighbors) != 2 or sg.GetTotalNumHs() != 0 or sg.GetFormalCharge() != 0 or
            mapping.get(carbon) != 'CB' or other in mapping or
            not _near(list(conf.GetAtomPosition(other)), partner) or
            any(padded.GetBondBetweenAtoms(index, i).GetBondType() != Chem.BondType.SINGLE
                for i in (carbon, other))):
        raise ValueError('Native SG must have single bonds to its mapped CB and exact partner SG, with no thiol H')
    return {'padded_sg_index': index, 'padded_partner_index': other,
            'padded_partner_xyz': list(conf.GetAtomPosition(other))}


def disulfide_evidence(record, pdbqt, polymer_bytes):
    """Verify reciprocal Meeko padded graph edges, then match scoring atom evidence."""
    if not record.disulfides:
        return None
    from .meeko_adapter import parse_pdbqt
    from rdkit import Chem

    context = ''
    try:
        monomers = json.loads(polymer_bytes)['monomers']
        if {r: m['residue_template_key'] for r, m in monomers.items()} != record.templates:
            raise ValueError('Native effective templates differ from confirmed state')
        members = {}
        for atom in parse_pdbqt(pdbqt).values():
            members.setdefault(residue_key(*atom.key[:3]), []).append(atom)
        sulfurs = {residue_key(*a.key[:3]): a.xyz for a in record.atoms if a.key[3] == 'SG'}
        pairs = []
        for first, second in record.disulfides:
            endpoints = []
            for resid, partner in ((first, second), (second, first)):
                context = f'{resid} SG -> {partner} SG'
                if sum(_near(site, sulfurs[partner]) for site in sulfurs.values()) != 1:
                    raise ValueError('Native partner coordinate cannot identify exactly one source sulfur')
                graph = _graph_site(Chem, monomers[resid], sulfurs[resid], sulfurs[partner])
                (sg,) = (a for a in members[resid] if a.key[3] == 'SG')
                template = record.templates[resid]
                charge = sum(a.charge for a in members[resid])
                expected = {'CYX': 0, 'NCYX': 1, 'CCYX': -1}[template]
                if (sg.atom_type != 'SA' or not _near(sg.xyz, sulfurs[resid]) or abs(charge-expected) > 0.02 or
                        any(a.element == 'H' and (a.key[3].lstrip('123').startswith('HG') or
                            math.dist(a.xyz, sg.xyz) < 1.55) for a in members[resid])):
                    raise ValueError('Scoring SG type/coordinates, thiol H or declared-state residue charge disagrees')
                endpoints.append(dict(graph, residue=resid, partner=partner, template=template,
                    pdbqt_serial=sg.serial, pdbqt_xyz=list(sg.xyz), pdbqt_type=sg.atom_type,
                    sg_partial_charge=sg.charge, residue_partial_charge_sum=round(charge, 4),
                    expected_residue_charge=expected, thiol_hydrogen_count=0))
            pairs.append({'distance_angstrom': math.dist(sulfurs[first], sulfurs[second]), 'endpoints': endpoints})
        return {'schema_id': 'aidd-meeko-disulfides-v1', 'polymer_sha256': sha256_bytes(polymer_bytes),
                'pairs': pairs, 'note': _NOTE}
    except (KeyError, ValueError, TypeError, IndexError, RuntimeError) as exc:
        raise PreparationError('RECEPTOR_DISULFIDE_NATIVE', f'{context} {exc}'.strip(),
                               stage='receptor', blocked=False) from exc


def check_disulfide_evidence(record, pdbqt, polymer_bytes, retained):
    expected = disulfide_evidence(record, pdbqt, polymer_bytes)
    if retained != expected:
        raise PreparationError('RECEPTOR_DISULFIDE_EVIDENCE', 'Native graph receipt differs from checked source and output.',
                               stage='receptor', blocked=False)
    return expected
