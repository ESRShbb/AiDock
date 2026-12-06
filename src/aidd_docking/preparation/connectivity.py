"""Normalize PDB connectivity against exact atom identities in one selected model."""
from collections import defaultdict
from math import dist
import re

from .contracts import PreparationError

# Provisional contradiction guard for observed SG coordinates.
DISULFIDE_MIN_ANGSTROM = 1.5
DISULFIDE_MAX_ANGSTROM = 2.5
WATER = {'HOH', 'WAT', 'DOD'}
GLYCANS = {'NAG', 'NDG', 'MAN', 'BMA', 'FUC', 'GAL', 'GLC', 'BGC', 'SIA'}
ALKALI_METALS = {'Li', 'Na', 'K', 'Rb', 'Cs'}
HALIDES = {'F', 'Cl', 'Br', 'I'}
MONOVALENT = ALKALI_METALS | HALIDES
ION_COMPONENTS = frozenset({'monovalent_ion', 'metal_component', 'unresolved_ion_component'})
METALS = ALKALI_METALS | {'Mg', 'Ca', 'Mn', 'Fe', 'Co', 'Ni', 'Cu', 'Zn', 'Cd', 'Sr', 'Ba', 'Hg'}


def component_class(members):
    """Classify an observed heterogen instance from its full atom inventory."""
    if not members or any(not atom['line'].startswith('HETATM') for atom in members):
        return 'other_component'
    elements = {atom['element'] for atom in members}
    sites = {(atom['name'], atom['element']) for atom in members}
    alternates = {atom['altloc'] for atom in members}
    one_atom = len(members) == 1 or (len(alternates) == len(members) and '' not in alternates)
    if one_atom and len(sites) == 1 and elements <= MONOVALENT:
        return 'monovalent_ion'
    if elements & METALS:
        return 'metal_component'
    if elements <= HALIDES:
        return 'unresolved_ion_component'
    if members[0]['instance'][3] in WATER:
        return 'water'
    if members[0]['instance'][3] in GLYCANS:
        return 'glycan_component'
    return 'other_component'


def heterogen_classes(atoms):
    groups = defaultdict(list)
    for atom in atoms:
        if atom['line'].startswith('HETATM'):
            groups[atom['instance']].append(atom)
    return {instance: component_class(members) for instance, members in groups.items()}


def _report(model, raw_records, bonds, stops, linked_components):
    return {'model': model, 'raw_records': raw_records, 'bonds': bonds, 'stops': stops,
            'linked_components': linked_components}


def _endpoint(line, start, kind):
    if kind == 'SSBOND':
        atom, altloc = 'SG', ''
    else:
        atom, altloc = line[start:start+4].strip(), line[start+4:start+5].strip()
        start += 5
    name = line[start:start+3].strip()
    chain = line[start+4:start+5]
    offset = 6 if kind == 'SSBOND' else 5
    number = line[start+offset:start+offset+4].strip()
    insertion = line[start+offset+4:start+offset+5].strip()
    if (not atom or not name or len(chain) != 1 or not re.fullmatch(r'-?\d+', number)
            or (kind == 'SSBOND' and name != 'CYS')):
        raise ValueError('Malformed named endpoint')
    return (chain, number, insertion, name), atom, altloc


def _serials(line):
    fields = [line[i:i+5] for i in range(6, len(line.rstrip()), 5)]
    ids = [int(field) for field in fields]
    if (len(ids) < 2 or any(i <= 0 for i in ids) or
            any(len(field) != 5 for field in fields)):
        raise ValueError('Malformed or source-only CONECT')
    return ids


def _residue(atom):
    chain, number, insertion, _ = atom['instance']
    return f'{chain}:{number}{insertion}'


def _identity(atom):
    return dict({k: atom[k] for k in ('name', 'serial', 'element', 'altloc', 'occupancy')},
                instance=list(atom['instance']), xyz=list(atom['xyz']))


def _describe(endpoint):
    instance = endpoint.get('instance')
    if instance is None:
        return f"serial {endpoint.get('serial', '?')}"
    chain, number, insertion, name = instance
    return f"{name} {chain}:{number}{insertion} {endpoint['name']}"


def classify_connectivity(lines, atoms, model, chains, *, reference=None, ref=()):
    """Return an ordered raw ledger, normalized bonds, and scoped stops."""
    by_serial = {a['serial']: a for a in atoms}
    components = heterogen_classes(atoms)
    named = defaultdict(list)
    for atom in atoms:
        named[(atom['instance'], atom['name'])].append(atom)
    ambiguous_serials = set()
    if any(line.startswith('MODEL ') for line in lines):
        for line in lines:
            if line.startswith(('ATOM  ', 'HETATM')) and line[6:11].strip().isdigit():
                number = int(line[6:11])
                if number in by_serial and line[12:27] != by_serial[number]['line'][12:27]:
                    ambiguous_serials.add(number)

    ledger, bonds, stops = [], {}, []
    active = None
    reference_ids = {a['serial'] for a in ref}
    reference_edges = set()
    for line_no, line in enumerate(lines, 1):
        kind = line[:6].strip()
        if kind == 'MODEL':
            active = int(line[10:14])
        if kind == 'ENDMDL':
            active = None
        if kind not in ('SSBOND', 'LINK', 'CONECT', 'MODRES'):
            continue
        record = {'line': line_no, 'record': line.rstrip('\r\n'), 'record_model': active, 'kind': kind}
        ledger.append(record)
        if active is not None and active != model:
            record['scope'] = 'different_model'
            continue
        try:
            if kind == 'MODRES':
                if line[16:17] in chains:
                    stops.append(dict(record, classification='modified_residue',
                        reason=f'Modified residue {line[12:27].strip()} requires reviewed chemical representation.',
                        next_action='Supply a supported, explicitly reviewed modified-residue input.'))
                continue
            symmetry = [line[59:65].strip(), line[66:72].strip()] if kind != 'CONECT' else ['', '']
            if kind == 'CONECT':
                source, *targets = _serials(line)
                entries = []
                for target in targets:
                    ids = (source, target)
                    resolved = [by_serial.get(i) if active is not None or i not in ambiguous_serials else None for i in ids]
                    hints = [{**_identity(by_serial[i]), 'ambiguous_model_serial': i in ambiguous_serials}
                             if i in by_serial else {'serial': i} for i in ids]
                    entries.append((resolved, hints))
            else:
                starts = (11, 25) if kind == 'SSBOND' else (12, 42)
                specs = [_endpoint(line, start, kind) for start in starts]
                hints = [{'instance': list(instance), 'name': name, 'altloc': alt} for instance, name, alt in specs]
                candidates = [named[instance, name] if kind == 'SSBOND' else
                              [a for a in named[instance, name] if a['altloc'] == alt]
                              for instance, name, alt in specs]
                for hint, matches in zip(hints, candidates):
                    hint['candidates'] = [_identity(atom) for atom in matches]
                entries = [([matches[0] if len(matches) == 1 else None for matches in candidates], hints)]
        except ValueError as exc:
            stops.append(dict(record, classification='unresolved_connectivity', reason=str(exc),
                              next_action='Correct the source record with exact model and atom identities.'))
            continue

        for ordinal, (resolved, hints) in enumerate(entries, 1):
            endpoints = [_identity(atom) if atom else hint for atom, hint in zip(resolved, hints)]
            evidence = dict(record, target_ordinal=ordinal, symmetry=symmetry, endpoints=endpoints)
            instances = [ep.get('instance') for ep in endpoints]
            touches = any(i and (i[0] in chains or tuple(i) == reference) for i in instances)
            outside = not touches and all(atom or hint.get('candidates') for atom, hint in zip(resolved, hints))
            if outside:
                classification, reason, action = 'outside_selection', '', ''
            elif not all(resolved) or resolved[0] is resolved[1]:
                classification, reason, action = ('unresolved_connectivity',
                    'Cannot resolve two distinct endpoints in the selected model.',
                    'Provide exact, unique atom identities with compatible model and alternate location.')
            else:
                classification, reason, action = _classify_pair(resolved, symmetry, chains, reference, named, components)
                serials = tuple(sorted(a['serial'] for a in resolved))
                if kind == 'CONECT' and classification == 'reference_internal' and set(serials) <= reference_ids:
                    reference_edges.add(serials)

            # Record symmetric CONECT and parallel LINK/SSBOND as one edge
            # when they resolve to the same identity-image pair.
            pair_key = tuple(sorted(((ep.get('serial', 0), repr(ep['instance']) if 'instance' in ep else '',
                                      ep.get('name', ''), ep.get('altloc', ''), sym or '1555')
                                     for ep, sym in zip(endpoints, symmetry))))
            bond = bonds.setdefault(pair_key, {'model': model, 'classification': classification,
                'endpoints': endpoints, 'symmetry': symmetry, 'records': []})
            bond['records'].append(evidence)
            if reason:
                if classification == 'unresolved_connectivity':
                    bond['classification'] = classification
                stops.append(dict(evidence, classification=classification,
                                  reason=' – '.join(map(_describe, endpoints)) + '. ' + reason, next_action=action))

    disulfides = [bond for bond in bonds.values() if bond['classification'] == 'disulfide']
    partners = defaultdict(list)
    for bond in disulfides:
        for endpoint in bond['endpoints']:
            partners[endpoint['serial']].append(bond)
    for matches in partners.values():
        if len(matches) != 1:
            for bond in matches:
                bond['classification'] = 'conflicting_disulfide'
                stops.append(dict(bond['records'][0], classification='conflicting_disulfide',
                    reason=' – '.join(map(_describe, bond['endpoints'])) + '. SG has multiple declared partners.',
                    next_action='Resolve the source sulfur partner before choosing CYX templates.'))
    bond_list = list(bonds.values())
    return _report(model, ledger, bond_list, stops, _linked_components(bond_list, atoms)), sorted(reference_edges)


def _classify_pair(atoms, symmetry, chains, reference, named, components):
    instances = [a['instance'] for a in atoms]
    selected = [a['line'].startswith('ATOM  ') and a['instance'][0] in chains for a in atoms]
    same_image = all(s in ('', '1555') for s in symmetry)
    if reference is not None and reference in instances:
        if all(tuple(i) == reference for i in instances) and same_image:
            return 'reference_internal', '', ''
        return ('reference_external', 'The reference has an external or symmetry-related bond.',
                'Use a method that explicitly supports the linked reference chemistry.')
    if all(a['name'] == 'SG' and a['element'] == 'S' and a['instance'][3] == 'CYS' for a in atoms):
        if (all(selected) and same_image and all(not a['altloc'] and a['occupancy'] == 1
                and len(named[a['instance'], 'SG']) == 1 for a in atoms)
                and DISULFIDE_MIN_ANGSTROM <= dist(*(a['xyz'] for a in atoms)) <= DISULFIDE_MAX_ANGSTROM):
            return 'disulfide', '', ''
        return ('unresolved_disulfide',
                'Require two selected unique blank-altloc full-occupancy CYS SG atoms in the identity image '
                f'and a 1.5–2.5 Å separation (observed {dist(*(a["xyz"] for a in atoms)):.3f} Å).',
                'Review the exact partner, model, chains, conformer and symmetry; declare both CYX states.')
    for first, second in (atoms, atoms[::-1]):
        if (first['instance'][3] == 'ASN' and first['name'] == 'ND2' and first['element'] == 'N'
                and second['instance'][3] in GLYCANS and second['name'] == 'C1' and second['element'] == 'C'
                and first['line'].startswith('ATOM  ') and second['line'].startswith('HETATM')):
            return ('n_glycan_link', 'Candidate ASN N-glycan attachment requires intact component review.',
                    'Use a supported glycan-aware method or supply a validated dry projection with '
                    'complete glycan extent, retained ASN chemistry and pocket/interface/symmetry evidence.')
    ion_classes = {components.get(atom['instance']) for atom in atoms if atom['line'].startswith('HETATM')}
    if ion_classes & ION_COMPONENTS:
        action = ('Preserve the metal component and use a method supporting its site chemistry.'
                  if 'metal_component' in ion_classes
                  else 'Preserve the ion and review its exact contacts, host interface and symmetry before considering ion-specific scoring.')
        return 'ion_coordination', 'Explicit ion contact; coordination and functional role require review.', action
    if all(a['instance'][3] in GLYCANS and a['line'].startswith('HETATM') for a in atoms) and instances[0] != instances[1]:
        return ('glycan_component_link', 'Inter-residue glycan edge defines the component extent.',
                'Resolve the complete attached glycan graph before any scoring projection.')
    if instances[0] == instances[1] and same_image and not any(selected):
        return 'component_internal', '', ''
    return ('unknown_or_covalent', 'The record asserts an unhandled bond or crystal-image contact.',
            'Preserve both partners and supply a method supporting the exact connection.')


def _linked_components(bonds, atoms):
    """Follow observed glycan-to-glycan records from each exact attachment."""
    inventory = defaultdict(list)
    for atom in atoms:
        if atom['line'].startswith('HETATM'):
            inventory[atom['instance']].append(atom['serial'])
    adjacency = defaultdict(set)
    for bond in bonds:
        ends = [tuple(a.get('instance', ())) for a in bond['endpoints']]
        if (len(set(ends)) == 2 and all(i in inventory and i[3] in GLYCANS for i in ends)
                and all(a.get('serial') for a in bond['endpoints'])
                and all(sym in ('', '1555') for sym in bond['symmetry'])):
            a, b = ends
            adjacency[a].add(b)
            adjacency[b].add(a)
    result = []
    for bond in bonds:
        if bond['classification'] != 'n_glycan_link':
            continue
        root = next(tuple(a['instance']) for a in bond['endpoints'] if a['instance'][3] in GLYCANS)
        extent = {root}
        pending = [root]
        while pending:
            neighbors = adjacency[pending.pop()] - extent
            pending.extend(sorted(neighbors))
            extent.update(neighbors)
        related = [i for i, edge in enumerate(bonds) if
                   any(tuple(end.get('instance', ())) in extent for end in edge['endpoints'])]
        result.append({'attachment': bond['endpoints'],
                       'instances': [{'instance': list(i), 'atom_serials': sorted(inventory[i])} for i in sorted(extent)],
                       'bond_indices': related, 'extent_basis': 'Observed identity-image source records; completeness unverified'})
    return result


def disulfide_pairs(report):
    return [sorted(_residue(a) for a in b['endpoints']) for b in report['bonds'] if b['classification'] == 'disulfide']


def require_pairs(report, declared, *, stage):
    observed = {frozenset(pair) for pair in disulfide_pairs(report)}
    if observed and observed != {frozenset(pair) for pair in declared}:
        raise PreparationError('RECEPTOR_DISULFIDE_SOURCE',
            f'Observed SG connectivity {sorted(sorted(p) for p in observed)} must exactly match declared CYX pairs.',
            stage=stage)


def selected_ssbond_records(report):
    """Write identity-image edges using portable residue IDs, never mixed CONECT rows."""
    records = []
    for bond in report['bonds']:
        if bond['classification'] != 'disulfide':
            continue
        a, b = sorted(ep['instance'] for ep in bond['endpoints'])
        records.append(f'SSBOND {len(records)+1:3d} CYS {a[0]} {a[1]:>4}{a[2] or " "}   '
                       f'CYS {b[0]} {b[1]:>4}{b[2] or " "}{"":23}{"1555":>6} {"1555":>6}\n')
    return records


def receptor_connectivity(lines, chains):
    """Use the common inventory and classifier for an already-selected receptor."""
    from .intake import scan_model
    model = next((int(line[10:14]) for line in lines if line.startswith('MODEL ')), 1)
    if not any(line.startswith(('SSBOND', 'LINK  ', 'CONECT', 'MODRES')) for line in lines):
        return _report(model, [], [], [], [])
    data = ''.join(line.rstrip('\r\n') + '\n' for line in lines).encode('ascii')
    _, atoms, _ = scan_model(data, model)
    return classify_connectivity(lines, atoms, model, chains)[0]
