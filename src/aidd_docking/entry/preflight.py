"""Advisory raw-input diagnostics. No execution config, writes or authorization."""
from __future__ import annotations

from collections import defaultdict
import math
import re
from pathlib import Path

from ._io import read_file, sha
from aidd_docking.preparation.contracts import PreparationError
from aidd_docking.preparation.intake import _instance, map_reference, scan_model
from aidd_docking.preparation.connectivity import (
    classify_connectivity, selected_ssbond_records, component_class, ION_COMPONENTS,
)
from aidd_docking.preparation.ligand import inspect_ligand
from aidd_docking.preparation.repair import diagnose_receptor, SiteContext
from aidd_docking.preparation.sdf_format import normalize_sdf_format
from aidd_docking.preparation.site import geometry_from_points


def preflight(complex_pdb, *, model, chains, reference, authority_sdf, reference_altloc='', padding=6.0):
    """Return aidd-preflight-v1; a clear report never authorizes preparation.

    Paths are read once with the existing bounded regular-file reader. Minimal
    selectors are explicit; no full state, hidden exclusions or pH is chosen.
    The reference role is independent of any future docking ligand.
    """
    key = _instance(reference)
    if (type(model) is not int or model < 1 or type(chains) not in (list, tuple) or not chains or
        any(type(c) is not str or not re.fullmatch('[A-Za-z0-9]', c) for c in chains) or
        len(set(chains)) != len(chains) or type(reference_altloc) is not str or
        not re.fullmatch('[A-Za-z]?', reference_altloc) or type(padding) not in (int, float) or padding != 6.0):
        raise PreparationError('PREFLIGHT_INPUT', 'Explicit positive model, unique chains, exact altloc and fixed 6.0 A padding required')
    sources = {}
    for role, value in (('complex_pdb', complex_pdb), ('authority_sdf', authority_sdf)):
        path = Path(value).absolute()
        if path.name == 'paseo.json':
            raise PreparationError('PREFLIGHT_INPUT', 'Private configuration is not a molecular input')
        data = read_file(path)
        sources[role] = {'path': str(path), 'sha256': sha(data), 'size_bytes': len(data), 'data': data}
    identity = {k: {f: v for f, v in item.items() if f != 'data'} for k, item in sources.items()}
    axes, findings = {}, []

    def finding(axis, code, message, *, evidence=None, decision='input_fix', status='BLOCKED', next_action=None):
        item = {'axis': axis, 'code': code, 'status': status, 'message': message,
                'evidence': evidence or {}, 'inputs': identity, 'decision': decision,
                'responsible_party': 'input_owner' if decision == 'input_fix' else 'scientific_reviewer',
                'next_action': next_action or {'input_fix': 'Supply corrected explicitly identified input, then repeat read-only preflight.',
                    'reviewed_modeling_choice': 'Review this specific evidence and record an explicit supported choice before execution.',
                    'unsupported_use_another_method': 'Use a separately reviewed supported input or another method; no automatic repair/exclusion.'}[decision]}
        findings.append(item)
        axes.setdefault(axis, {'status': 'PASS', 'evidence': {}})
        if status in ('BLOCKED', 'REVIEW_REQUIRED'):
            if axes[axis]['status'] != 'BLOCKED': axes[axis]['status'] = status

    def failure(axis, exc):
        finding(axis, exc.code, str(exc), evidence=getattr(exc, 'evidence', {}),
                decision='unsupported_use_another_method' if exc.code == 'LIGAND_CIP_BUDGET' else 'input_fix')

    def skipped(axis, upstream):
        axes[axis] = {'status': 'NOT_ASSESSED', 'evidence': {'upstream_codes': list(dict.fromkeys(upstream)),
                    'reason': 'Required upstream evidence was refused or unavailable; no inferred success.'}}

    ligand = None
    try:
        normalized, formatting = normalize_sdf_format(sources['authority_sdf']['data'])
        ligand = inspect_ligand(normalized, 'sdf_3d_trusted')
        axes['ligand'] = {'status': 'PASS', 'evidence': {'heavy_atoms': len(ligand.heavy_indices),
             'stereo': ligand.stereo, 'ring_conformation': ligand.ring_conformation,
             'authority_format_normalization': formatting, 'coordinate_generation': False}}
        if ligand.ring_conformation:
            finding('ligand', 'FIXED_RING_CONFORMATION', 'The rigid backend keeps its input ring conformations fixed; no ring-pucker sampling.',
                    evidence=ligand.ring_conformation, decision='reviewed_modeling_choice', status='WARNING')
    except PreparationError as exc:
        failure('ligand', exc)
    try:
        lines, atoms, selected = scan_model(sources['complex_pdb']['data'], model)
    except PreparationError as exc:
        failure('complex', exc)
        for axis in ('reference', 'components', 'connectivity', 'receptor', 'raw_site', 'map_reference', 'site_bound_receptor'):
            skipped(axis, [exc.code])
        return _finish(identity, model, chains, reference, reference_altloc, axes, findings)
    protein = [a for a in atoms if a['line'].startswith('ATOM  ') and a['instance'][0] in chains]
    axes['complex'] = {'status': 'PASS', 'evidence': {'model': model, 'atom_records': len(atoms)}}
    for chain in chains:
        if not any(a['instance'][0] == chain for a in protein):
            finding('complex', 'INTAKE_SELECTION_MISSING', 'Selected protein chain has no ATOM records', evidence={'chain': chain})
    ref_all = [a for a in atoms if a['instance'] == key]
    ref = [a for a in ref_all if a['element'] not in ('H', 'D', 'T') and a['altloc'] in ('', reference_altloc)]
    axes['reference'] = {'status': 'PASS', 'evidence': {'instance': list(key), 'heavy_atoms': len(ref), 'altloc': reference_altloc}}
    if component_class(ref_all) in ION_COMPONENTS:
        finding('reference', 'INTAKE_REFERENCE', 'An ion or metal component cannot serve as the small-molecule reference.')
    elif (not ref or any(a['line'].startswith('ATOM  ') for a in ref_all) or
        (reference_altloc and not any(a['altloc'] == reference_altloc for a in ref_all)) or
        (not reference_altloc and any(a['altloc'] for a in ref_all)) or
        len({a['name'] for a in ref}) != len(ref) or any(a['occupancy'] != 1 for a in ref)):
        finding('reference', 'INTAKE_REFERENCE', 'Require an exact nonprotein reference, explicit available altloc, unique heavy names and full occupancy')
    ref_valid = axes['reference']['status'] == 'PASS'
    ref_xyz = tuple(a['xyz'] for a in ref) if ref_valid else ()
    connectivity, edges = classify_connectivity(lines, atoms, model, chains, reference=key, ref=ref)
    axes['connectivity'] = {'status': 'PASS', 'evidence': {
        'records': connectivity['raw_records'], 'bonds': connectivity['bonds'], 'model': model,
        'linked_components': connectivity['linked_components']}}
    for stop in connectivity['stops']:
        finding('connectivity', 'INTAKE_CONNECTIVITY', stop['reason'], evidence=stop,
                decision='unsupported_use_another_method', next_action=stop['next_action'])
    for bond in connectivity['bonds']:
        if bond['classification'] == 'disulfide':
            finding('connectivity', 'RECEPTOR_DISULFIDE_REVIEW',
                    'Observed sulfur pair ' + ' / '.join(
                        f"{a['instance'][0]}:{a['instance'][1]}{a['instance'][2]} {a['name']}"
                        for a in bond['endpoints']) + '.',
                    evidence=bond, decision='reviewed_modeling_choice', status='REVIEW_REQUIRED',
                    next_action='Declare this pair and CYX at both endpoints, then verify the native graph.')
    groups = defaultdict(list)
    protein_ids = {a['serial'] for a in protein}
    for atom in atoms:
        if atom['serial'] not in protein_ids and atom['instance'] != key:
            groups[atom['instance']].append(atom)
    component_records = []
    axes['components'] = {'status': 'PASS', 'evidence': {'instances': component_records,
        'policy': 'inventory only; no water/cosolvent/component exclusion is authorized'}}
    for instance, members in groups.items():
        record = {'instance': list(instance), 'atom_records': len(members),
                  'reference_min_angstrom': min((math.dist(a['xyz'], xyz) for a in members for xyz in ref_xyz), default=None)}
        classification = component_class(members)
        record['classification'] = classification
        component_records.append(record)
        if classification in ION_COMPONENTS:
            finding('components', 'INTAKE_COMPONENT',
                    'Ion-specific scoring treatment is required. Generic cosolvent exclusions and chain selection cannot authorize omitting this component.',
                    evidence=record, decision='unsupported_use_another_method')
        elif classification == 'glycan_component' and instance[0] in chains:
            finding('components', 'INTAKE_COMPONENT',
                    'Dry glycan omission requires complete extent, retained ASN chemistry and pocket/interface/symmetry evidence.',
                    evidence=record, decision='unsupported_use_another_method')
        elif instance[0] in chains and classification != 'water':
            finding('components', 'INTAKE_COMPONENT', 'Retained-chain component needs explicit supported treatment',
                    evidence=record, decision='reviewed_modeling_choice', status='REVIEW_REQUIRED')
    # Advisory protein view retains the individually classified SG bonds.
    context = [l for l in lines if l.startswith(('REMARK 465', 'REMARK 470')) or (l.startswith('SEQRES') and l[11:12] in chains)]
    body = []; last = False
    protein_lines = {a['line'] for a in protein}
    for line in selected:
        # Atom lines below are selected by exact parsed source lines, including
        # model identity, not by changing occupancies or resolving altlocs.
        if line.startswith(('ATOM  ', 'HETATM')):
            last = line in protein_lines
            if last: body.append(line)
        elif line.startswith('TER') and last:
            body.append(line); last = False
    receptor = ''.join(context + selected_ssbond_records(connectivity) + body).encode('ascii') + b'END\n'
    names = {f'{a["instance"][0]}:{a["instance"][1]}{a["instance"][2]}': a['instance'][3] for a in protein}

    def receptor_axis(axis, site=None):
        try:
            diagnosis = diagnose_receptor(receptor, site=site)
            axes[axis] = {'status': 'PASS', 'evidence': {'diagnostic_view_sha256': sha(receptor),
                'source_complex_sha256': identity['complex_pdb']['sha256'], 'runnable_receptor': False,
                'diagnosis': diagnosis, 'residue_names': names}}
            for issue in diagnosis['issues']:
                evidence = dict(issue, residue_names={r: names.get(r) for r in issue['residues']})
                candidates = issue['evidence'].get('by_altloc', {})
                if candidates:
                    evidence['backbone_missing_by_altloc'] = {label: sorted(set(v) & {'N','CA','C','O'})
                                                              for label, v in candidates.items()}
                # No alternative is chosen here. If a complete-backbone altloc
                # exists, retain review rather than declare all choices unsupported.
                backbone = issue['code'] == 'missing_atoms' and bool(candidates) and all(
                    set(v) & {'N','CA','C','O'} for v in candidates.values())
                finding(axis, 'REPAIR_BACKBONE' if backbone else issue['code'],
                    'Missing main-chain atoms require another supported method' if backbone else 'Explicit receptor decision remains required',
                    evidence=evidence, decision='unsupported_use_another_method' if backbone else 'reviewed_modeling_choice',
                    status='BLOCKED' if backbone else 'REVIEW_REQUIRED')
        except PreparationError as exc:
            failure(axis, exc)
    receptor_axis('receptor')
    center = size = None
    if ref_valid:
        raw = [max(p[i] for p in ref_xyz) - min(p[i] for p in ref_xyz) + 2*padding for i in range(3)]
        axes['raw_site'] = {'status': 'PASS', 'evidence': {'raw_size_angstrom': raw, 'padding_angstrom': padding,
             'max_edge_angstrom': 30.0, 'coordinate_source': 'original selected PDB heavy atoms; no chemistry inferred'}}
        try:
            center, _, size = geometry_from_points(ref_xyz, padding=padding)
            axes['raw_site']['evidence'].update(center=list(center), size_angstrom=list(size))
        except PreparationError as exc:
            finding('raw_site', exc.code, str(exc), evidence=axes['raw_site']['evidence'], decision='unsupported_use_another_method')
    else:
        skipped('raw_site', ['INTAKE_REFERENCE'])
    def blocks_reference(item):
        if item['status'] != 'BLOCKED':
            return False
        if item['axis'] in ('ligand', 'reference', 'complex'):
            return True
        if item['axis'] != 'connectivity':
            return False
        evidence = item['evidence']
        if evidence['classification'] == 'reference_external':
            return True
        endpoints = evidence.get('endpoints')
        return evidence['classification'] == 'unresolved_connectivity' and (
            not endpoints or any(not ep.get('instance') or tuple(ep['instance']) == key for ep in endpoints))

    dependencies = [f['code'] for f in findings if blocks_reference(f)]
    mapped = None
    if dependencies:
        skipped('map_reference', dependencies)
    else:
        try:
            mapped, mapping = map_reference(sources['authority_sdf']['data'], ref, edges)
            axes['map_reference'] = {'status': 'PASS', 'evidence': mapping}
        except PreparationError as exc:
            failure('map_reference', exc)
    if mapped is not None and size is not None:
        receptor_axis('site_bound_receptor', SiteContext(sha(receptor), 'original-complex-' + identity['complex_pdb']['sha256'],
                                                       ref_xyz, center, size))
    else:
        upstream = [f['code'] for f in findings if f['axis'] in ('ligand', 'reference', 'raw_site', 'map_reference', 'connectivity', 'complex') and f['status'] == 'BLOCKED']
        skipped('site_bound_receptor', upstream or ['PREFLIGHT_DEPENDENCY'])
    return _finish(identity, model, chains, reference, reference_altloc, axes, findings)


def _finish(inputs, model, chains, reference, altloc, axes, findings):
    blocked = any(a['status'] in ('BLOCKED', 'REVIEW_REQUIRED', 'NOT_ASSESSED') for a in axes.values())
    return {'schema_id': 'aidd-preflight-v1', 'status': 'BLOCKED_OR_REVIEW_REQUIRED' if blocked else 'NO_BLOCKER_DETECTED',
            'exit_code': 2 if blocked else 0, 'inputs': inputs,
            'selectors': {'model': model, 'chains': list(chains), 'reference': reference, 'reference_altloc': altloc},
            'axes': axes, 'findings': findings, 'execution_authorized': False,
            'claim': 'Advisory read-only inventory, not preparation approval, scientific validation or an executable plan.'}


def format_text(report):
    import json
    rows = [report['schema_id'] + ': ' + report['status'], report['claim']]
    rows += [role + ': ' + item['sha256'] + ' ' + item['path'] for role, item in report['inputs'].items()]
    rows += [name + ': ' + item['status'] for name, item in report['axes'].items()]
    for f in report['findings']:
        evidence = f['evidence']
        # Keep exact IDs, missing-atom lists and measured distances in the
        # human view; the JSON form retains the complete original records.
        summary = {k: evidence[k] for k in ('instance', 'residues', 'residue_names', 'distance',
                   'reference_min_angstrom', 'raw_size_angstrom', 'padding_angstrom',
                   'max_recursive_iterations', 'native_message', 'record') if k in evidence}
        if 'evidence' in evidence:
            summary['issue'] = {k: v for k, v in evidence['evidence'].items() if k != 'records'}
        rows.append(f'{f["axis"]} / {f["code"]}: {f["message"]} | {f["decision"]} | {f["next_action"]}')
        if summary: rows.append('  evidence: ' + json.dumps(summary, sort_keys=True, allow_nan=False))
    return '\n'.join(rows) + '\n'
