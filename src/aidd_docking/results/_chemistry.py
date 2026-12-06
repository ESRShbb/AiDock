"""Authoritative topology and coordinate-bound provenance; no graph guessing."""
from __future__ import annotations

import io
import math

from aidd_docking.preparation.contracts import PreparationError
from aidd_docking.preparation.ligand import inspect_ligand
from aidd_docking.preparation.meeko_adapter import ligand_mapping, parse_pdbqt
from .contracts import MAX_LIGAND_ATOMS, ResultDeliveryError


def chem():
    try:
        from rdkit import Chem
        return Chem
    except ImportError as exc:
        raise ResultDeliveryError("RESULT_DEPENDENCY_MISSING", "RDKit is required for result chemistry", stage="materialization") from exc


def coordinates(mol):
    conf = mol.GetConformer()
    return tuple(tuple(float(v) for v in conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms()))


def read_sdf(data):
    Chem = chem()
    if data.count(b"$$$$") != 1 or data.split(b"$$$$", 1)[1].strip():
        raise ValueError("Require exactly one terminated SDF record")
    records = list(Chem.ForwardSDMolSupplier(io.BytesIO(data), sanitize=True, removeHs=False, strictParsing=True))
    mol = records[0] if len(records) == 1 else None
    if mol is None or not 0 < mol.GetNumAtoms() <= MAX_LIGAND_ATOMS or mol.GetNumConformers() != 1:
        raise ValueError("Require one nonempty supported molecule/conformer (at most512 atoms)")
    if not all(math.isfinite(v) for xyz in coordinates(mol) for v in xyz):
        raise ValueError("SDF coordinates must be finite")
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError("Disconnected chemical states are unsupported")
    from aidd_docking.preparation.stereo import accurate_cip_copy
    return accurate_cip_copy(mol)


def authoritative(data):
    try:
        record = inspect_ligand(data, "sdf_3d_trusted")
        if record.implicit_h or len(record.elements) > MAX_LIGAND_ATOMS:
            raise ValueError("Authoritative SDF must retain all explicit H and at most512 atoms")
        return record
    except (PreparationError, ValueError) as exc:
        raise ResultDeliveryError("RESULT_ATOM_MAP_FAILED", str(exc), stage="mapping") from exc


def remarks(text):
    """Parse semantic remark pairs, retaining both index domains explicitly."""
    result = {"smiles": None, "smiles_idx": {}, "h_parent": {}, "index_map": {}}
    empty_parent_record = False
    for line in text.splitlines():
        prefixes = (("REMARK SMILES IDX", "smiles_idx"), ("REMARK H PARENT", "h_parent"),
                    ("REMARK INDEX MAP", "index_map"))
        matched = False
        for prefix, key in prefixes:
            if not line.startswith(prefix):
                continue
            values = list(map(int, line[len(prefix):].split()))
            if key == "h_parent":
                if empty_parent_record or (not values and result[key]):
                    raise ValueError("Empty Meeko H PARENT record conflicts with another parent record")
                empty_parent_record = not values
            if len(values) % 2 or (not values and key != "h_parent"):
                raise ValueError("Malformed Meeko remark pair list")
            # H PARENT is parent-index -> serial and may repeat a parent.
            for index, serial in zip(values[::2], values[1::2]):
                if index < 1 or serial < 1:
                    raise ValueError("Meeko remark indices must be positive")
                pair_key, pair_value = (serial, index) if key == "h_parent" else (index, serial)
                if pair_key in result[key] or (key != "h_parent" and pair_value in result[key].values()):
                    raise ValueError("Duplicate Meeko remark identity")
                result[key][pair_key] = pair_value
            matched = True
            break
        if not matched and line.startswith("REMARK SMILES "):
            if result["smiles"] is not None:
                raise ValueError("Multiple Meeko SMILES records")
            result["smiles"] = line[len("REMARK SMILES "):].strip()
    return result


def chemical_key(mol):
    Chem = chem()
    heavy = Chem.RemoveHs(Chem.Mol(mol))
    # Canonical stereo SMILES includes charge, H state, connectivity and bond order.
    return Chem.MolToSmiles(heavy, isomericSmiles=True, canonical=True)


def validate_mapping(record, retained, original_text):
    """Use the retained map FIRST; remarks can cross-check it, never replace it."""
    try:
        if (retained.get("schema_id") != "aidd-preparation-atom-map-v1" or
            type(retained.get("sdf_index_base")) is not int or type(retained.get("pdbqt_serial_base")) is not int or
            retained.get("sdf_index_base") != 0 or retained.get("pdbqt_serial_base") != 1):
            raise ValueError("Unsupported retained atom-map schema/index bases")
        mol = record.molecule
        atoms = parse_pdbqt(original_text, ligand=True)
        mapped, merged = {}, []
        heavy_rows, hydrogen_rows = retained["ligand_heavy_atoms"], retained["ligand_hydrogens"]
        if type(heavy_rows) is not list or type(hydrogen_rows) is not list:
            raise ValueError("Retained ligand maps must be arrays")
        originals=[]
        for row in heavy_rows:
            original=row["original_index"]
            if type(original) is not int or original<0 or original in originals:
                raise ValueError("Invalid/duplicate retained original heavy-atom index")
            originals.append(original)
        seen = set()
        for row in heavy_rows + hydrogen_rows:
            index, serial = row["authoritative_index"], row["pdbqt_serial"]
            if type(index) is not int or not 0 <= index < mol.GetNumAtoms() or index in seen:
                raise ValueError("Duplicate/invalid authoritative atom index")
            seen.add(index)
            atom = mol.GetAtomWithIdx(index)
            if atom.GetAtomicNum() == 1:
                if row not in hydrogen_rows:
                    raise ValueError("Hydrogen appears in heavy-atom inventory")
                parent = list(atom.GetNeighbors())
                if len(parent) != 1:
                    raise ValueError("Hydrogen must have one authoritative parent")
                if serial is None:
                    if row["representation"] != "merged_nonpolar_h" or parent[0].GetAtomicNum() != 6:
                        raise ValueError("Only explicitly inventoried carbon-bound H may be missing")
                    merged.append(index)
                    continue
                if row["representation"] != "retained":
                    raise ValueError("Retained H representation disagrees with its serial")
            elif row not in heavy_rows or row["element"] != atom.GetSymbol():
                raise ValueError("Retained heavy-atom element mismatch")
            if type(serial) is not int or serial not in atoms or serial in mapped.values():
                raise ValueError("Missing/duplicate PDBQT serial")
            if atoms[serial].element != atom.GetSymbol():
                raise ValueError("Retained map/PDBQT element mismatch")
            if max(abs(a-b) for a,b in zip(record.coordinates[index], atoms[serial].xyz)) > 0.001000001:
                raise ValueError("Retained map disagrees with original coordinate-bound preparation")
            mapped[index] = serial
        if seen != set(range(mol.GetNumAtoms())) or set(mapped.values()) != set(atoms):
            raise ValueError("Retained map must cover all authoritative atoms and original PDBQT atoms")
        parsed = remarks(original_text)
        if parsed["index_map"]:
            checked, missing, _ = ligand_mapping(record, original_text)
            if checked != mapped or sorted(missing) != sorted(merged):
                raise ValueError("Meeko INDEX MAP contradicts retained authoritative correspondence")
        _validate_smiles_remarks(mol, mapped, parsed)
        return mapped, tuple(sorted(merged)), parsed
    except (PreparationError, ValueError, TypeError, KeyError, IndexError, AttributeError) as exc:
        raise ResultDeliveryError("RESULT_ATOM_MAP_FAILED", str(exc), stage="mapping") from exc


def _validate_smiles_remarks(mol, mapped, parsed):
    Chem = chem()
    if parsed["smiles"] is None:
        if parsed["smiles_idx"] or parsed["h_parent"]:
            raise ValueError("Meeko index/parent remarks lack a chemical SMILES record")
        return
    params = Chem.SmilesParserParams()
    params.removeHs = False
    smol = Chem.MolFromSmiles(parsed["smiles"], params)
    if smol is None or chemical_key(smol) != chemical_key(mol):
        raise ValueError("Meeko SMILES differs in graph/charge/H state/stereo")
    reverse = {serial: index for index, serial in mapped.items()}
    smap = parsed["smiles_idx"]
    if set(smap) != set(range(1, smol.GetNumAtoms()+1)):
        raise ValueError("Incomplete/ambiguous Meeko SMILES atom indices")
    for index, serial in smap.items():
        if serial not in reverse:
            raise ValueError("SMILES map serial not in retained provenance")
        a, b = smol.GetAtomWithIdx(index-1), mol.GetAtomWithIdx(reverse[serial])
        if (a.GetAtomicNum(), a.GetFormalCharge(), a.GetTotalNumHs(includeNeighbors=True)) != (
            b.GetAtomicNum(), b.GetFormalCharge(), b.GetTotalNumHs(includeNeighbors=True)):
            raise ValueError("SMILES atom correspondence contradicts authoritative chemistry")
    for bond in smol.GetBonds():
        a,b = (reverse[smap[i+1]] for i in (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()))
        other = mol.GetBondBetweenAtoms(a,b)
        if other is None or other.GetBondType() != bond.GetBondType():
            raise ValueError("SMILES mapped bonds contradict authoritative topology")
    if set(smap.values()) & set(parsed["h_parent"]):
        raise ValueError("PDBQT serial appears in both SMILES and H PARENT")
    for serial, parent in parsed["h_parent"].items():
        if serial not in reverse or parent not in smap:
            raise ValueError("Invalid H PARENT correspondence")
        h = mol.GetAtomWithIdx(reverse[serial])
        if h.GetAtomicNum() != 1 or [a.GetIdx() for a in h.GetNeighbors()] != [reverse[smap[parent]]]:
            raise ValueError("H PARENT contradicts retained polar-H parent")
    if set(smap.values()) | set(parsed["h_parent"]) != set(reverse):
        raise ValueError("Meeko SMILES/H remarks do not cover the original PDBQT")


def check_pose_remarks(text, original):
    try:
        parsed = remarks(text)
        empty_parent = any(line.strip() == "REMARK H PARENT" for line in text.splitlines())
        for key, value in parsed.items():
            if (value or (key == "h_parent" and empty_parent)) and value != original[key]:
                raise ValueError("Pose Meeko remarks contradict checked original provenance")
    except (ValueError, TypeError) as exc:
        raise ResultDeliveryError("RESULT_ATOM_MAP_FAILED", str(exc), stage="mapping") from exc


def materialize(record, mapped, merged, pose_atoms):
    """Preserve atom IDs/topology; construct only missing H in the NEW pose frame."""
    Chem = chem()
    try:
        template = record.molecule
        keep = [i for i in range(template.GetNumAtoms()) if i not in merged]
        old_to_partial = {old: new for new, old in enumerate(keep)}
        missing_by_parent = {}
        for old in merged:
            parent = template.GetAtomWithIdx(old).GetNeighbors()[0].GetIdx()
            missing_by_parent.setdefault(parent, []).append(old)
        rw = Chem.RWMol(template)
        rw.RemoveAllConformers()
        for index in sorted(merged, reverse=True):
            rw.RemoveAtom(index)
        partial = rw.GetMol()
        Chem.RemoveStereochemistry(partial)
        for old, index in old_to_partial.items():
            atom = partial.GetAtomWithIdx(index)
            atom.SetNoImplicit(True)
            atom.SetNumExplicitHs(len(missing_by_parent.get(old, ())))
        Chem.SanitizeMol(partial)
        conf = Chem.Conformer(len(keep))
        conf.Set3D(True)
        for old, index in old_to_partial.items():
            conf.SetAtomPosition(index, pose_atoms[mapped[old]].xyz)
        partial.AddConformer(conf)
        # Geometry-only completion on a NEW copy; no embedding, fit or optimization.
        completed = Chem.AddHs(partial, explicitOnly=True, addCoords=True)
        added_by_parent = {}
        for atom in list(completed.GetAtoms())[len(keep):]:
            if atom.GetAtomicNum() != 1 or len(list(atom.GetNeighbors())) != 1:
                raise ValueError("H completion produced unexpected atoms")
            parent = keep[atom.GetNeighbors()[0].GetIdx()]
            added_by_parent.setdefault(parent, []).append(atom.GetIdx())
        if {p:len(v) for p,v in missing_by_parent.items()} != {p:len(v) for p,v in added_by_parent.items()}:
            raise ValueError("H completion changed authoritative hydrogen count/parents")
        result = Chem.Mol(template)
        result.RemoveAllConformers()
        out = Chem.Conformer(template.GetNumAtoms())
        out.Set3D(True)
        for old in keep:
            out.SetAtomPosition(old, pose_atoms[mapped[old]].xyz)
        for parent, indices in missing_by_parent.items():
            for old, generated in zip(sorted(indices), sorted(added_by_parent[parent])):
                xyz = completed.GetConformer().GetAtomPosition(generated)
                # Match delivered V2000 coordinate precision before downstream QC.
                out.SetAtomPosition(old, tuple(round(float(v), 4) for v in xyz))
        result.AddConformer(out)
        xyz = coordinates(result)
        if not all(math.isfinite(v) for point in xyz for v in point):
            raise ValueError("Nonfinite constructed hydrogen coordinates")
        if any(xyz[index] != pose_atoms[serial].xyz for index,serial in mapped.items()):
            raise ValueError("Materialization changed mapped heavy/retained-H coordinates")
        origins = [{"authoritative_index":a.GetIdx(), "parent_authoritative_index":a.GetNeighbors()[0].GetIdx(),
                    "origin":"constructed_nonpolar_h" if a.GetIdx() in merged else "retained_pdbqt_h",
                    "pdbqt_serial":mapped.get(a.GetIdx())} for a in result.GetAtoms() if a.GetAtomicNum()==1]
        return result, origins
    except (ValueError, TypeError, KeyError, IndexError, RuntimeError) as exc:
        raise ResultDeliveryError("RESULT_MATERIALIZATION_FAILED", str(exc), stage="materialization") from exc
