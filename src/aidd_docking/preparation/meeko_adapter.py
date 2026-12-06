"""Native Meeko adapters; adapted from prepare_pdbqt.py/prepare_receptor.sh.

Repository sources are MIT. Meeko remains an external LGPL-2.1 dependency;
no third-party implementation is vendored. Only inspected 0.8.0 is targeted.
"""
from __future__ import annotations

from dataclasses import dataclass
import importlib.metadata
import json
import math
from pathlib import Path
import subprocess
import sys
from .contracts import PreparationError
from ._keys import residue_key, equivalent_atom_blocks
from aidd_docking.core.authorization import require_execute_authorized

TYPES = {'H':'H', 'HD':'H', 'HS':'H', 'C':'C', 'A':'C', 'N':'N', 'NA':'N', 'NS':'N',
         'OA':'O', 'OS':'O', 'F':'F', 'P':'P', 'S':'S', 'SA':'S', 'Cl':'Cl', 'Br':'Br', 'I':'I'}


@dataclass(frozen=True)
class PDBQTAtom:
    serial: int
    key: tuple[str, str, str, str]
    residue: str
    element: str
    xyz: tuple[float,float,float]
    charge: float
    atom_type: str


def parse_pdbqt(text: str, *, ligand: bool = False):
    atoms = {}
    try:
        for line in text.splitlines():
            if not line.startswith(('ATOM  ', 'HETATM')):
                continue
            serial = int(line[6:11]); xyz = tuple(float(line[a:b]) for a,b in ((30,38),(38,46),(46,54)))
            charge = float(line[70:76]); atom_type = line[77:].strip()
            if serial <= 0 or serial in atoms or atom_type not in TYPES or not all(math.isfinite(v) for v in (*xyz, charge)):
                raise ValueError('duplicate/invalid serial, atom type, charge or coordinates')
            atoms[serial] = PDBQTAtom(serial, (line[21],line[22:26].strip(),line[26].strip(),line[12:16].strip()),
                                     line[17:20].strip(), TYPES[atom_type], xyz, charge, atom_type)
        if not atoms:
            raise ValueError('no atom records')
        lines = text.splitlines()
        if ligand:
            if lines.count('ROOT') != 1 or lines.count('ENDROOT') != 1 or sum(l.startswith('TORSDOF ') for l in lines)!=1:
                raise ValueError('missing/duplicate ligand torsion records')
            if lines.index('ROOT') >= lines.index('ENDROOT') or int(next(l for l in lines if l.startswith('TORSDOF ')).split()[1]) < 0:
                raise ValueError('invalid ligand root/torsion count')
            stack = []
            for line in lines:
                if line.startswith(('BRANCH ', 'ENDBRANCH ')):
                    fields = line.split(); edge = tuple(map(int, fields[1:]))
                    if len(edge) != 2 or any(i not in atoms for i in edge):
                        raise ValueError('invalid torsion edge')
                    if fields[0] == 'BRANCH':
                        stack.append(edge)
                    elif not stack or stack.pop() != edge:
                        raise ValueError('unbalanced torsion branches')
            if stack:
                raise ValueError('unbalanced torsion branches')
        elif any(l.startswith(('ROOT', 'BRANCH', 'TORSDOF', 'BEGIN_RES')) for l in lines):
            raise ValueError('flexible receptor records are unsupported')
    except (ValueError, IndexError) as exc:
        raise PreparationError('PDBQT_INVALID', f'Invalid PDBQT: {exc}', blocked=False) from exc
    return atoms


def ligand_mapping(record, text):
    atoms = parse_pdbqt(text, ligand=True)
    index_map = {}
    try:
        for line in text.splitlines():
            if line.startswith('REMARK INDEX MAP'):
                nums = list(map(int,line[len('REMARK INDEX MAP'):].split()))
                if len(nums)%2:
                    raise ValueError('odd index map length')
                for index, serial in zip(nums[::2],nums[1::2]):
                    if index<=0 or index>len(record.elements) or index-1 in index_map or serial not in atoms or serial in index_map.values():
                        raise ValueError('missing/duplicate/invalid atom map')
                    index_map[index-1] = serial
        if not set(record.heavy_indices).issubset(index_map) or set(index_map.values())!=set(atoms):
            raise ValueError('atom map must cover every heavy atom and every PDBQT atom')
        maximum = 0.0
        for index,serial in index_map.items():
            atom = atoms[serial]
            if record.elements[index] != atom.element:
                raise ValueError('map element mismatch')
            delta = max(abs(a-b) for a,b in zip(record.coordinates[index],atom.xyz))
            maximum = max(maximum, delta)
            if delta > 0.001000001:
                raise ValueError('mapped coordinates changed beyond PDBQT precision')
        merged = [i for i,e in enumerate(record.elements) if i not in index_map]
        if any(record.elements[i]!='H' for i in merged):
            raise ValueError('unmapped non-hydrogen atom')
        # Only carbon-bound hydrogens may be absent from the PDBQT representation.
        for index in merged:
            atom = record.molecule.GetAtomWithIdx(index)
            neighbors = list(atom.GetNeighbors())
            if len(neighbors)!=1 or neighbors[0].GetAtomicNum()!=6:
                raise ValueError('unmapped polar hydrogen')
        return index_map, merged, maximum
    except (ValueError, IndexError) as exc:
        raise PreparationError('LIGAND_MAP_INVALID', str(exc), stage='ligand', blocked=False) from exc


def receptor_mapping(record, text, effective_templates):
    if effective_templates != record.templates:
        raise PreparationError('RECEPTOR_TEMPLATE_CHANGED', 'Effective Meeko templates differ from declared state', stage='receptor', blocked=False)
    atoms = parse_pdbqt(text)
    expected_residues = {(a.key[0],a.key[1],a.key[2]):a.residue_name for a in record.atoms}
    heavy = {}
    output_keys=set()
    for serial,a in atoms.items():
        if a.key in output_keys or expected_residues.get(a.key[:3]) != a.residue:
            raise PreparationError('RECEPTOR_MAP_INVALID', 'Duplicate atom or changed output residue identity', stage='receptor', blocked=False)
        output_keys.add(a.key)
        if a.element == 'H':
            continue
        if a.key in heavy:
            raise PreparationError('RECEPTOR_MAP_INVALID', 'Duplicate receptor atom key', stage='receptor', blocked=False)
        heavy[a.key] = a
    if set(heavy) != {a.key for a in record.atoms}:
        raise PreparationError('RECEPTOR_COORDINATES_CHANGED', 'Receptor heavy-atom/residue coverage changed; no complete correspondence', stage='receptor', blocked=False)
    sources = {a.key:a for a in record.atoms}
    correspondence = {key:key for key in sources}
    by_residue = {}
    for source in record.atoms:
        by_residue.setdefault(source.key[:3], []).append(source)

    def matches(source, target):
        return (target.element == source.element and target.residue == source.residue_name and
                max(abs(a-b) for a,b in zip(source.xyz,target.xyz)) <= 0.001000001)

    # Start with name identity. Only complete, explicitly allowed permutations
    # may repair a mismatch; never do unrestricted nearest-neighbor matching.
    for prefix, group in by_residue.items():
        resid = residue_key(*prefix)
        for block in equivalent_atom_blocks(group[0].residue_name, effective_templates[resid]):
            permutation = {prefix+(a,):prefix+(b,) for pair in block for a,b in (pair,pair[::-1])}
            if not set(permutation).issubset(sources):
                continue
            if all(matches(sources[k],heavy[k]) for k in permutation):
                continue
            if all(matches(sources[k],heavy[v]) for k,v in permutation.items()):
                correspondence.update(permutation)

    mapping, maximum = [], 0.0
    for source in record.atoms:
        target = heavy[correspondence[source.key]]
        delta = max(abs(a-b) for a,b in zip(source.xyz,target.xyz)); maximum=max(maximum,delta)
        if target.element != source.element or target.residue != source.residue_name or delta>0.001000001:
            raise PreparationError('RECEPTOR_COORDINATES_CHANGED', 'Receptor element/residue/coordinates changed', stage='receptor', blocked=False)
        row = {'chain':source.key[0], 'residue_number':source.key[1], 'insertion_code':source.key[2],
               'atom_name':source.key[3], 'element':source.element, 'pdbqt_serial':target.serial}
        if source.key != target.key:
            row['pdbqt_atom_name'] = target.key[3]
        mapping.append(row)
    if len({row['pdbqt_serial'] for row in mapping}) != len(mapping):
        raise PreparationError('RECEPTOR_COORDINATES_CHANGED', 'Equivalent-name mapping is not one-to-one', stage='receptor', blocked=False)
    return mapping, maximum


def receptor_name_swaps(mapping):
    """Derive the audit list from the coordinate-bound heavy atom map."""
    return [{'residue':residue_key(row['chain'],row['residue_number'],row['insertion_code']),
             'original_name':row['atom_name'],'pdbqt_name':row['pdbqt_atom_name']}
            for row in mapping if row.get('pdbqt_atom_name',row['atom_name']) != row['atom_name']]


def require_meeko():
    try:
        version = importlib.metadata.version('meeko')
    except importlib.metadata.PackageNotFoundError as exc:
        raise PreparationError('DEPENDENCY_MISSING', 'Install Meeko separately; native preparation target is 0.8.0') from exc
    if version != '0.8.0':
        raise PreparationError('DEPENDENCY_VERSION', f'Meeko {version} has not been inspected; adapter requires 0.8.0')
    return version


class MeekoLigandAdapter:
    identity = 'meeko-0.8.0-ligand-v1'

    def prepare(self, record, *, authorization):
        require_execute_authorized(authorization)
        version = require_meeko()
        try:
            from meeko import MoleculePreparation, PDBQTWriterLegacy
        except ImportError as exc:
            raise PreparationError('DEPENDENCY_MISSING', 'Meeko optional/transitive dependencies are unavailable') from exc
        preparator = MoleculePreparation(charge_model='gasteiger', compute_charges=True, merge_these_atom_types=('H',), rigid_macrocycles=True)
        setups = preparator.prepare(record.molecule)
        if len(setups) != 1:
            raise PreparationError('MEEKO_SETUP_COUNT', 'Exactly one Meeko setup is required', blocked=False)
        if any(atom.is_pseudo_atom for atom in setups[0].atoms):
            raise PreparationError('MEEKO_PSEUDOATOM', 'Pseudoatom mapping is unsupported', blocked=False)
        text, ok, error = PDBQTWriterLegacy.write_string(setups[0], add_index_map=True, remove_smiles=False, bad_charge_ok=False)
        if ok is not True or not isinstance(text,str) or not text.strip():
            raise PreparationError('MEEKO_WRITE', f'Meeko writer refused/empty: {error}', blocked=False)
        ligand_mapping(record, text)
        return text, {'adapter':self.identity, 'meeko_version':version, 'charge_model':'gasteiger',
                      'compute_charges':True, 'merge_these_atom_types':['H'], 'add_index_map':True, 'bad_charge_ok':False,
                      'transformations':['compute_gasteiger_partial_charges','merge_nonpolar_h_for_pdbqt']}


def receptor_argv(input_path: Path, prefix: Path, templates: dict, *, executable=None):
    # Use the installed native Python module, never a shell or repository helper.
    return [executable or sys.executable, '-m', 'meeko.cli.mk_prepare_receptor',
            '--read_pdb', str(input_path), '-o', str(prefix), '-p', '-j',
            '--set_template', ','.join(f'{k}={v}' for k,v in sorted(templates.items())),
            '--compute_charges', '--charge_model', 'gasteiger']


class MeekoReceptorAdapter:
    identity = 'meeko-0.8.0-receptor-v1'

    def prepare(self, input_path, record, *, work_dir, authorization):
        require_execute_authorized(authorization)
        version = require_meeko()
        from .occupancy import check_model_input, adapter_model_evidence
        if record.unobserved_model is not None:check_model_input(Path(input_path).read_bytes(),record)
        prefix = work_dir / 'native_receptor'
        argv = receptor_argv(input_path, prefix, record.templates)
        proc = subprocess.run(argv, cwd=work_dir, capture_output=True, timeout=120, check=False, shell=False)
        (work_dir/'receptor.stdout').write_bytes(proc.stdout)
        (work_dir/'receptor.stderr').write_bytes(proc.stderr)
        if proc.returncode != 0:
            raise PreparationError('MEEKO_RECEPTOR', f'Meeko receptor exited {proc.returncode}; inspect isolated attempt logs', stage='receptor', blocked=False)
        output = prefix.with_suffix('.pdbqt'); metadata = prefix.with_suffix('.json')
        if not output.is_file() or output.is_symlink() or not metadata.is_file() or metadata.is_symlink():
            raise PreparationError('RECEPTOR_OUTPUT_MISSING', 'Meeko receptor PDBQT/parameterized JSON missing', stage='receptor', blocked=False)
        payload = json.loads(metadata.read_text())
        # Polymer.json_encoder emits monomers with residue_template_key.
        effective = {k:v['residue_template_key'] for k,v in payload['monomers'].items()}
        text = output.read_text()
        mapping,_ = receptor_mapping(record, text, effective)
        if record.unobserved_model is not None:check_model_input(Path(input_path).read_bytes(),record)
        preservation=adapter_model_evidence(record,mapping)
        from ._meeko_disulfides import disulfide_evidence
        disulfides = disulfide_evidence(record, text, metadata.read_bytes()) if record.disulfides else None
        return text, effective, {'adapter':self.identity, 'meeko_version':version,
                                'charge_model':'gasteiger', 'compute_charges':True,
                                'templates':effective,
                                'equivalent_name_swaps':receptor_name_swaps(mapping),
                                'reviewed_segments':[list(segment) for segment in record.segments],
                                'transformations':['add_missing_hydrogens','compute_gasteiger_partial_charges','merge_nonpolar_h_for_pdbqt'],
                                'module':'meeko.cli.mk_prepare_receptor',
                                'argv_flags':receptor_argv(Path(input_path.name),Path(prefix.name),record.templates)[3:],
                                **({'unobserved_model_preservation':preservation} if preservation is not None else {}),
                                **({'disulfides':disulfides} if disulfides is not None else {})}
