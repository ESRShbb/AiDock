"""An explicitly chosen, source-bound scoring projection for one C-terminal N."""
from __future__ import annotations

from dataclasses import dataclass
import math
import re
from collections import defaultdict

from aidd_docking.core.digests import sha256_bytes
from .contracts import PreparationError, digest
from .intake import _atom, _conect_serials, _instance, select_complex
from .meeko_adapter import parse_pdbqt
from .receptor import SIDECHAINS, VARIANTS
from .repair import RepairPolicy, _PDBFIXER_GEOMETRY_IDENTITY, _parse, _within
from ._keys import residue_key
from .site import SiteDefinition, reference_heavy_coordinates

POLICY = 'omit_distal_incomplete_terminal_stub_v1'
CLEARANCE = 8.0
INTERFACE_SCREEN = 5.0
SUPPORTED_COMPONENT_ELEMENTS = {'B', 'C', 'N', 'O', 'F', 'Si', 'P', 'S', 'Cl', 'Br', 'I'}
HYDROGEN_ELEMENTS = {'H', 'D', 'T'}
WATER_RESIDUES = {'HOH', 'WAT', 'DOD'}
EXCLUDE_NONESSENTIAL = 'exclude_nonessential_noncovalent'
_MISSING_ROW = re.compile(r'REMARK 465\s+(?:(\d+)\s+)?([A-Z0-9]{3})\s+(\w)\s+(-?\d+)([A-Za-z]?)\s*')
_MISSING_PREFIX = re.compile(r'REMARK 465\s+(?:(\d+)\s+)?([A-Z0-9]{3})\s+(\w)\s+\S')
SIDECHAIN_CHARGE = {'ARG': 1, 'LYS': 1, 'HIP': 1, 'ASP': -1, 'GLU': -1}


def refuse(code, message):
    raise PreparationError('PROJECTION_' + code, message, stage='site_preparation')


def check_option(value):
    fields = {'policy', 'residue', 'reviewed_by', 'role_evidence', 'assembly_evidence', 'component_evidence'}
    if (type(value) is not dict or not fields <= set(value) <= fields | {'component_exclusions'} or
        any(type(value[k]) is not str or not value[k].strip() for k in fields) or
        value['policy'] != POLICY or not re.fullmatch(r'[A-Za-z0-9]:-?\d+', value['residue'])):
        refuse('OPTION', 'Declare the versioned policy, one exact residue, reviewer, and terminal role, assembly and component evidence')

    if 'component_exclusions' in value:
        _component_decisions(value['component_exclusions'])


def _component_decisions(records):
    if type(records) is not list or not records:
        refuse('COMPONENT', 'Use a nonempty list of reviewed component exclusions, or omit it')
    decisions = {}
    for row in records:
        if (type(row) is not dict or set(row) != {'instance', 'decision', 'evidence'} or
            row['decision'] != EXCLUDE_NONESSENTIAL or type(row['evidence']) is not str or not row['evidence'].strip()):
            refuse('COMPONENT', 'Each component needs an explicit nonessential noncovalent exclusion and evidence')
        key = _instance(row['instance'])
        if key in decisions:
            refuse('COMPONENT', 'Duplicate component exclusion review')
        decisions[key] = row
    return decisions


def _bound_option(binding):
    if type(binding) is not dict or set(binding) != {'option', 'source_sha256', 'selector'}:
        refuse('SOURCE', 'Projection requires a bound original-complex selection')
    check_option(binding['option'])


def _sequence(lines, chain, model, observed):
    records = [row for row in lines if row.startswith('SEQRES') and row[11:12] == chain]
    try:
        sequence = [name for row in records for name in row[19:70].split()]
        valid = (bool(records) and [int(row[7:10]) for row in records] == list(range(1, len(records)+1))
                 and {int(row[13:17]) for row in records} == {len(sequence)})
    except ValueError:
        valid = False
    missing = {}
    for row in lines:
        match = _MISSING_ROW.fullmatch(row)
        if match is None:
            prefix = _MISSING_PREFIX.match(row)
            if prefix and prefix[3] == chain and (prefix[1] is None or int(prefix[1]) == model):
                refuse('BOUNDARY', 'Malformed missing-residue annotation on the selected chain and model')
            continue
        annotated_model, name, annotated_chain, raw_number, insertion = match.groups()
        if annotated_chain != chain or (annotated_model is not None and int(annotated_model) != model):
            continue
        number = int(raw_number)
        if name not in SIDECHAINS:
            refuse('BOUNDARY', 'Missing terminal residues need explicit standard residue identities')
        if insertion or min(observed) <= number <= max(observed) or number in missing:
            refuse('BOUNDARY', 'Missing-residue annotations must specify unique residues outside the observed interval')
        missing[number] = name
    aligned = dict(sorted((missing | observed).items()))
    if (not valid or list(aligned) != list(range(min(aligned), max(aligned)+1)) or
        sequence != list(aligned.values())):
        refuse('BOUNDARY', 'SEQRES must match contiguous numbered observed residues and their recorded terminal extensions')
    result = {'seqres': sequence, 'residue_numbers': list(aligned),
              'unobserved_n_prefix': [n for n in aligned if n < min(observed)]}
    suffix = [n for n in aligned if n > max(observed)]
    if suffix:
        result['unobserved_c_suffix'] = suffix
    return result


def _atom_fact(atom):
    return {k: list(atom[k]) if k == 'xyz' else atom[k]
            for k in ('resid', 'resname', 'name', 'serial', 'element', 'altloc', 'occupancy', 'xyz')}


def _outside(xyz, site):
    return math.sqrt(sum(max(abs(x-c)-s/2, 0)**2 for x, c, s in zip(xyz, site.center, site.size)))


def _clear(points, site):
    distance = min(_outside(xyz, site) for xyz in points)
    if distance < CLEARANCE:
        refuse('CLEARANCE', 'The omitted atom and all endpoint atoms must be at least 8 Å outside the fixed box')
    return distance


def _original_model(original, selector):
    lines = original.decode('ascii').splitlines()
    model = None if any(line.startswith('MODEL ') for line in lines) else 1
    for line in lines:
        if line.startswith('MODEL '):
            model = int(line[10:14])
        if line.startswith('ENDMDL'):
            model = None
        if model == selector['model'] and line.startswith(('ATOM  ', 'HETATM')):
            yield _atom(line)


def _context(original, selector, chain, anchors, option):
    reference = _instance(selector['reference'])
    reviewed = _component_decisions(option['component_exclusions']) if 'component_exclusions' in option else {}
    excluded = {_instance(row['instance']): row['reason'] for row in selector['exclude_residues']}
    components = defaultdict(list)
    interface = []
    atoms = list(_original_model(original, selector))
    for atom in atoms:
        instance = atom['instance']
        if instance == reference:
            continue
        if atom['element'] not in SUPPORTED_COMPONENT_ELEMENTS | HYDROGEN_ELEMENTS:
            refuse('COMPONENT', 'Metal or unsupported component element requires a separate chemistry route')
        if atom['line'].startswith('HETATM'):
            if instance[3] in WATER_RESIDUES:
                if atom['element'] not in {'O'} | HYDROGEN_ELEMENTS:
                    refuse('COMPONENT', 'Water-labelled instance has unsupported chemistry')
                continue
            components[instance].append(atom['serial'])
        elif instance[0] != chain:
            interface.append(atom['xyz'])
    if set(components) != set(reviewed) or not set(components) <= set(excluded):
        refuse('COMPONENT', 'Every non-water component needs a matching exact intake exclusion and individual review')
    if components:
        by_serial = {atom['serial']: atom['instance'] for atom in atoms}
        for line in original.decode('ascii').splitlines():
            if not line.startswith('CONECT'):
                continue
            first, *neighbors = _conect_serials(line)
            source = by_serial.get(first)
            for other in neighbors:
                target = by_serial.get(other)
                if source != target and (source in components or target in components):
                    refuse('COMPONENT', 'A reviewed component has an external CONECT endpoint')
    nearest = min((math.dist(x, y) for x in anchors for y in interface), default=None)
    if nearest is not None and nearest <= INTERFACE_SCREEN:
        refuse('INTERFACE', 'An observed chain interface is within 5 Å of the stub or new endpoint')
    decisions = [dict(reviewed[key], atom_serials=sorted(components[key]), intake_reason=excluded[key])
                 for key in sorted(components)]
    return nearest, decisions


@dataclass(frozen=True)
class Projection:
    data: bytes
    state: dict
    trace: dict


def project(selected, original, binding, site, state):
    """Classify and derive an atom-preserving input to the existing atom repair."""
    _bound_option(binding)
    if original is None or sha256_bytes(original) != binding['source_sha256']:
        refuse('SOURCE', 'Retain the exact original complex used to select the observed receptor')
    selector = binding['selector']
    checked, preview, reference, _, selection = select_complex(original, selector)
    if checked != selected or not site.reference_coordinates:
        refuse('SOURCE', 'Original selection and confirmed observed reference must bind this site')
    if any(atom['element'] not in SUPPORTED_COMPONENT_ELEMENTS for atom in reference):
        refuse('REFERENCE', 'Projection requires an observed organic reference without metal centers')
    if sorted(reference_heavy_coordinates(preview, 'pdb')) != sorted(site.reference_coordinates):
        refuse('REFERENCE', 'Site ligand coordinates differ from the selected original ligand')
    option = binding['option']
    rid = option['residue']
    lines, residues, _, records, breaks = _parse(selected)
    stub = residues.get(rid)
    if stub is None:
        refuse('MASK', 'The exact selected stub residue is absent')
    chain = stub['chain']
    chain_ids = [key for key, value in residues.items() if value['chain'] == chain]
    if len(chain_ids) < 3 or rid != chain_ids[-1] or breaks.count(rid) != 1:
        refuse('BOUNDARY', 'Require a chain-end TER and at least two retained residues')
    ter = [i for i, line in enumerate(lines) if line.startswith('TER') and
           line[17:27] == lines[stub['atoms'][-1]['line']][17:27]]
    if len(ter) != 1 or ter[0] != stub['atoms'][-1]['line'] + 1:
        refuse('BOUNDARY', 'TER identity must match the terminal observed residue')
    if (stub['name'] not in SIDECHAINS or len(stub['atoms']) != 1 or
        any((a['name'], a['element'], a['record'], a['altloc'], a['occupancy']) != ('N', 'N', 'ATOM', '', 1.0)
            for a in stub['atoms'])):
        refuse('MASK', 'Only one standard C-terminal residue with exactly one fully occupied linking N is supported')
    if any(residues[key]['insertion'] for key in chain_ids):
        refuse('BOUNDARY', 'Insertion-coded construct mapping is outside this policy')
    observed = {residues[key]['number']: residues[key]['name'] for key in chain_ids}
    if list(observed) != list(range(min(observed), max(observed)+1)) or len(observed) != len(chain_ids):
        refuse('BOUNDARY', 'Require ordered unique construct residue identities')
    sequence = _sequence(lines, chain, selector['model'], observed)
    endpoint_id = chain_ids[-2]
    endpoint = residues[endpoint_id]
    expected = {'N', 'CA', 'C', 'O', *SIDECHAINS.get(endpoint['name'], '').split()}
    endpoint_atoms = endpoint['atoms']
    if (endpoint['name'] not in SIDECHAINS or endpoint_id in breaks or stub['number'] != endpoint['number'] + 1 or
        len(endpoint_atoms) != len(expected) or {a['name'] for a in endpoint_atoms} != expected or
        any(a['altloc'] or a['occupancy'] != 1 or a['record'] != 'ATOM' for a in endpoint_atoms)):
        refuse('ENDPOINT', 'Require the adjacent, unambiguous, complete heavy-atom neighbor without OXT')
    c = next(a for a in endpoint_atoms if a['name'] == 'C')
    peptide_distance = math.dist(c['xyz'], stub['atoms'][0]['xyz'])
    policy = RepairPolicy()
    if not _within(peptide_distance, policy.peptide_CN_min_angstrom, policy.peptide_CN_max_angstrom):
        refuse('ENDPOINT', 'The observed linking C–N distance is outside the peptide window')
    if any(row.startswith(('LINK  ', 'CONECT', 'MODRES', 'SSBOND')) for row in records):
        refuse('COMPONENT', 'Selected protein connectivity needs a supported chemistry route')
    if any(line.startswith((b'LINK  ', b'SSBOND', b'MODRES')) for line in original.splitlines()):
        refuse('COMPONENT', 'Original complex has special connectivity or modified-residue records')
    points = [a['xyz'] for a in stub['atoms'] + endpoint_atoms]
    interface, exclusions = _context(original, selector, chain, points, option)
    ligand_min = min(math.dist(x, y) for x in points for y in site.reference_coordinates)
    if ligand_min <= INTERFACE_SCREEN:
        refuse('REFERENCE_CONTACT', 'Observed reference ligand contacts the proposed change')
    clearance = _clear(points, site)
    if (type(state) is not dict or state.get('source_sha256') != sha256_bytes(selected) or
        type(state.get('templates')) is not dict or set(state['templates']) != set(residues) or
        state.get('ionization_confirmed') is not True or state.get('termini', {}).get(chain) != {'n': 'charged', 'c': 'charged'}):
        refuse('STATE', 'Declare exact observed-chain templates and confirmed charged termini/ionization')
    templates = dict(state['templates'])
    base = templates[endpoint_id]
    if (base not in VARIANTS.get(endpoint['name'], {endpoint['name']}) or base == 'CYX' or
        templates[rid] not in {'C'+v for v in VARIANTS.get(stub['name'], {stub['name']})} or
        any(rid in pair or endpoint_id in pair for pair in state.get('disulfides', []))):
        refuse('STATE', 'The observed end and the new endpoint need supported explicit base/terminal templates')
    del templates[rid]
    templates[endpoint_id] = 'C' + base
    # TER belongs to the scoring topology. Selected observation bytes remain intact.
    original_ter = lines[ter[0]]
    lines[ter[0]] = original_ter[:17] + lines[c['line']][17:27] + original_ter[27:]
    del lines[stub['atoms'][0]['line']]
    data = ''.join(lines).encode('ascii')
    trace = {
        'policy': POLICY, 'review': option, 'original_sha256': sha256_bytes(original),
        'selected_sha256': sha256_bytes(selected), 'projection_input_sha256': sha256_bytes(data),
        'selectors': selection['selectors'], 'reference_pdb_sha256': selection['reference_pdb_sha256'],
        'site_digest': digest(site.to_dict()), 'site': site.to_dict(),
        'mask': ['N'], 'materiality': 'supported_distal', 'sequence': sequence,
        'boundary': 'observed_construct_c_end', 'omitted': [_atom_fact(a) for a in stub['atoms']],
        'endpoint': {'residue': endpoint_id, 'template': templates[endpoint_id], 'base_template': base,
                     'terminal_charge': -1, 'sidechain_charge': SIDECHAIN_CHARGE.get(base, 0),
                     'added_heavy_atoms': ['OXT'], 'observed_peptide_cn_angstrom': peptide_distance},
        'clearance_angstrom': CLEARANCE, 'observed_min_outside_box_angstrom': clearance,
        'observed_ligand_min_angstrom': ligand_min, 'observed_other_chain_min_angstrom': interface,
        'missing_atom_geometry': 'unknown', 'builder_route': 'existing_atom_only_repair',
        'note': f'{rid} remains in the selected observations. The scoring receptor omits its incomplete stub and models {endpoint_id} as a charged C terminus.',
    }
    if sequence.get('unobserved_c_suffix'):
        trace['boundary'] = 'observed_c_end_before_annotated_missing_tail'
        trace['note'] += ' The annotated unobserved C-terminal tail remains unmodeled.'
    if exclusions:
        trace['component_exclusions'] = exclusions
    return Projection(data, dict(state, templates=templates, source_sha256=sha256_bytes(data)), trace)


def projection_report(projection, selected, derived, pdbqt, repair_report, adapter):
    """Recompute source-to-scoring identity and endpoint checks without placement."""
    trace = projection.trace
    endpoint = trace['endpoint']
    rid = endpoint['residue']
    _, _, original, _, _ = _parse(selected)
    _, _, output, _, _ = _parse(derived)
    by_key = {(a['resid'], a['name']): a for a in output}
    retained = []
    dropped_altlocs = {a['source_serial'] for a in repair_report['deleted_atoms']}
    omitted = {a['serial'] for a in trace['omitted']}
    for a in original:
        if a['serial'] in omitted or a['serial'] in dropped_altlocs:
            continue
        b = by_key.get((a['resid'], a['name']))
        if b is None or a['xyz'] != b['xyz']:
            refuse('IDENTITY', 'Retained observed atom is absent or changed in scoring PDB')
        retained.append({'observed': _atom_fact(a), 'scoring_serial': b['serial']})
    additions = [_atom_fact(by_key[(a['residue'], a['atom_name'])]) for a in repair_report['added_atoms']]
    if [a['name'] for a in additions if a['resid'] == rid] != ['OXT']:
        refuse('ENDPOINT', 'Only OXT may be added to the new endpoint in the scoring PDB')
    site = SiteDefinition.from_dict(trace['site'])
    atoms = [a for a in parse_pdbqt(pdbqt).values() if residue_key(*a.key[:3]) == rid]
    oxygens = {a.key[3]: a.atom_type for a in atoms if a.element == 'O'}
    if (oxygens.get('O') != 'OA' or oxygens.get('OXT') != 'OA' or
        adapter.get('templates') != projection.state['templates'] or
        adapter.get('reviewed_segments') != repair_report['state_changes']['segments'] or
        repair_report['tool_settings'].get('missing_atoms', {}).get('adapter') != _PDBFIXER_GEOMETRY_IDENTITY):
        refuse('TYPING', 'Scoring endpoint must use the declared Meeko template and both carboxylate oxygen types')
    distance = _clear([a.xyz for a in atoms] + [a['xyz'] for a in output if a['resid'] == rid], site)
    expected = endpoint['terminal_charge'] + endpoint['sidechain_charge']
    charge = math.fsum(a.charge for a in atoms)
    rounding = len(atoms) * .0005 + 1e-6
    if abs(charge-expected) > rounding:
        refuse('CHARGE', f'Serialized Meeko endpoint charge {charge:.4f} differs from expected {expected:+d}')
    return dict(trace, scoring_pdb_sha256=sha256_bytes(derived), scoring_pdbqt_sha256=sha256_bytes(pdbqt.encode()),
                retained=retained, alternate_records_removed=[_atom_fact(a) for a in original if a['serial'] in dropped_altlocs],
                additions=additions, repair_report_digest=repair_report['self_digest'],
                builder_evidence={'backbone_reconstruction_calls': 0, 'endpoint_heavy_additions': 1,
                                  'companion_heavy_additions': len(additions)-1, 'atom_builder': repair_report['tool_settings']},
                endpoint_checks={'minimum_outside_box_angstrom': distance, 'expected_formal_charge': expected,
                                 'serialized_charge': charge, 'rounding_tolerance': rounding,
                                 'pdbqt_atoms': [dict(serial=a.serial, name=a.key[3], xyz=list(a.xyz), charge=a.charge,
                                                      atom_type=a.atom_type) for a in atoms]})
