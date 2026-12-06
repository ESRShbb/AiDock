"""Deterministic PDB connectivity and prepared graph receipt regressions."""

import pytest

from aidd_docking.preparation.connectivity import classify_connectivity, disulfide_pairs, selected_ssbond_records
from aidd_docking.preparation.contracts import PreparationError
from aidd_docking.preparation.intake import scan_model, select_complex
from aidd_docking.preparation.repair import diagnose_receptor
from test_preparation_contracts import atom_line


def atom(serial, name, res, chain, number, pos, element, *, het=False, alt='', insertion=''):
    line = atom_line(serial, name, res, chain, number, pos, element)
    return ('HETATM' if het else line[:6]) + line[6:16] + (alt or ' ') + line[17:26] + (insertion or ' ') + line[27:]


def link(a, b, symmetry='1555'):
    return f'LINK        {a[12:27]}               {b[12:27]}  {"1555":>6} {symmetry:>6}\n'


def classify(lines, chains=('A',), model=1):
    raw, atoms, _ = scan_model(''.join(lines).encode(), model)
    return classify_connectivity(raw, atoms, model, chains)


SG1 = atom(1, 'SG', 'CYS', 'A', 11, (0., 0., 0.), 'S', insertion='B')
SG2 = atom(2, 'SG', 'CYS', 'A', 12, (2., 0., 0.), 'S')
REF = atom(3, 'C1', 'REF', 'A', 20, (5., 0., 0.), 'C', het=True)
SELECTOR = dict(model=1, chains=['A'], reference_altloc='', dry_receptor=True, exclude_residues=[],
                reference=dict(chain='A', number='20', insertion='', name='REF'))


def test_unique_edge_retains_duplicates_and_insertion_and_raw_record():
    raw_edges = ['CONECT    1    2    2\n', 'CONECT    2    1\n', link(SG2, SG1)]
    report, _ = classify([SG1, SG2, *raw_edges])
    assert disulfide_pairs(report) == [['A:11B', 'A:12']]
    assert len(report['bonds'][0]['records']) == 4
    assert [r['record'] for r in report['raw_records']] == [line.rstrip('\n') for line in raw_edges]
    encoded = selected_ssbond_records(report)
    assert disulfide_pairs(classify([SG1, SG2, *encoded])[0]) == [['A:11B', 'A:12']]
    receptor, _, _, edges, receipt = select_complex(''.join([SG1, SG2, REF, *raw_edges]).encode(), SELECTOR)
    assert edges == []
    assert SG1.encode() in receptor and SG2.encode() in receptor
    assert b'CONECT' not in receptor
    assert receipt['connectivity'] == classify([SG1, SG2, REF, *raw_edges])[0]
    assert disulfide_pairs(diagnose_receptor(receptor)['connectivity']) == [['A:11B', 'A:12']]


@pytest.mark.parametrize('scenario', ('unselected_partner', 'altloc', 'geometry', 'symmetry', 'multiple_partners'))
def test_sulfur_pair_negatives(scenario):
    a, b = SG1, SG2
    if scenario == 'unselected_partner':
        b = b[:21]+'B'+b[22:]
    if scenario == 'altloc':
        b = b[:16]+'A'+b[17:]
    if scenario == 'geometry':
        b = b[:30]+f'{4.:8.3f}'+b[38:]
    rows = [a, b, link(a, b, '2565' if scenario == 'symmetry' else '1555')]
    if scenario == 'multiple_partners':
        c = atom(4, 'SG', 'CYS', 'A', 13, (0., 2., 0.), 'S')
        rows += [c, link(a, c)]
    evidence, _ = classify(rows)
    assert not disulfide_pairs(evidence)
    assert evidence['stops'][0]['classification'] in ('unresolved_disulfide', 'conflicting_disulfide')
    assert 'SG' in evidence['stops'][0]['reason']


def test_other_chain_requires_identities_and_conect_scoped_to_record_model():
    a = SG1[:21]+'B'+SG1[22:]
    b = SG2[:21]+'B'+SG2[22:]
    other = link(a, b)
    assert not classify([a, b, other])[0]['stops']
    assert classify([a, other])[0]['stops'][0]['classification'] == 'unresolved_connectivity'
    rows = ['MODEL        1\n', SG1, SG2, 'CONECT    1    2\n', 'ENDMDL\n',
            'MODEL        2\n', a, b, 'ENDMDL\n']
    report, _ = classify(rows, ('B',), model=2)
    assert not report['bonds'] and report['raw_records'][0]['scope'] == 'different_model'
    report, _ = classify(rows + ['CONECT    1    2\n'], ('B',), model=2)
    assert report['stops'][0]['classification'] == 'unresolved_connectivity'


def test_component_extent_partner_and_external_reference_are_distinct():
    asn = atom(8, 'ND2', 'ASN', 'A', 15, (0., 0., 0.), 'N')
    root = atom(9, 'C1', 'NAG', 'G', 1, (1.45, 0., 0.), 'C', het=True)
    oxygen = atom(10, 'O4', 'NAG', 'G', 1, (2., 0., 0.), 'O', het=True)
    second = atom(11, 'C1', 'NAG', 'G', 2, (3.4, 0., 0.), 'C', het=True)
    sodium = atom(12, 'NA', 'NA', 'A', 40, (0., 2.4, 0.), 'Na', het=True)
    zinc = atom(13, 'ZN', 'ZN', 'A', 41, (0., 2.2, 0.), 'Zn', het=True)
    source = ''.join([asn, root, oxygen, second, sodium, zinc, REF, link(asn, root), link(oxygen, second),
                      link(asn, sodium, '2565'), link(asn, zinc), link(asn, REF)]).encode()
    with pytest.raises(PreparationError) as caught:
        select_complex(source, SELECTOR)
    report = caught.value.evidence
    assert [s['classification'] for s in report['stops']] == [
        'n_glycan_link', 'ion_coordination', 'ion_coordination', 'reference_external']
    assert report['stops'][1]['symmetry'] == ['1555', '2565']
    assert 'Preserve' in report['stops'][2]['next_action']
    assert [i['atom_serials'] for i in report['linked_components'][0]['instances']] == [[9, 10], [11]]


@pytest.mark.parametrize('change', ('partner_position', 'hydrogen', 'type', 'charge', 'receipt', None))
def test_native_receipt_binds_scoring_and_reciprocal_graph(change):
    from types import SimpleNamespace
    import json

    Chem = pytest.importorskip('rdkit.Chem')
    from aidd_docking.preparation._meeko_disulfides import check_disulfide_evidence, disulfide_evidence

    first, second = 'A:11', 'A:12'
    templates = {first: 'NCYX', second: 'CCYX'}
    coords = {first: (0., 0., 0.), second: (2., 0., 0.)}
    record = SimpleNamespace(templates=templates, disulfides=((first, second),), atoms=[
        SimpleNamespace(key=('A', '11', '', 'SG'), xyz=coords[first]),
        SimpleNamespace(key=('A', '12', '', 'SG'), xyz=coords[second]),
    ])
    monomers = {}
    pdbqt = []
    for i, (resid, partner) in enumerate(((first, second), (second, first))):
        carbon_xyz = (coords[resid][0], 1.8, 0.)
        graph = Chem.MolFromSmiles('CSSC')
        conformer = Chem.Conformer(graph.GetNumAtoms())
        partner_xyz = (20., 0., 0.) if i == 0 and change == 'partner_position' else coords[partner]
        for j, xyz in enumerate((carbon_xyz, coords[resid], partner_xyz, (coords[partner][0], -1.8, 0.))):
            conformer.SetAtomPosition(j, xyz)
        graph.AddConformer(conformer)
        monomers[resid] = dict(atom_name=['CB', 'SG'], molsetup_mapidx={'0': 0, '1': 1},
                              residue_template_key=templates[resid], padded_mol=Chem.MolToJSON(graph))
        number = int(resid.split(':')[1])
        charge = (1 if i == 0 else -1) if change != 'charge' else 0
        pdbqt.append(atom_line(3*i+1, 'CB', 'CYS', 'A', number, carbon_xyz, 'C', pdbqt=True, charge=charge))
        row = atom_line(3*i+2, 'SG', 'CYS', 'A', number, coords[resid], 'S', pdbqt=True)
        pdbqt.append(row if change == 'type' else row.rstrip()+'A\n')
        if change == 'hydrogen':
            pdbqt.append(atom_line(3*i+3, 'HG', 'CYS', 'A', number, (coords[resid][0], 0., 1.3), 'H', pdbqt=True))
    polymer = json.dumps({'monomers': monomers}).encode()
    scoring = ''.join(pdbqt)
    if change in ('partner_position', 'hydrogen', 'type', 'charge'):
        with pytest.raises(PreparationError) as caught:
            disulfide_evidence(record, scoring, polymer)
        assert caught.value.code == 'RECEPTOR_DISULFIDE_NATIVE'
        return
    receipt = disulfide_evidence(record, scoring, polymer)
    assert [e['expected_residue_charge'] for e in receipt['pairs'][0]['endpoints']] == [1, -1]
    if change == 'receipt':
        receipt['pairs'][0]['endpoints'][0]['pdbqt_serial'] = 999
        with pytest.raises(PreparationError) as caught:
            check_disulfide_evidence(record, scoring, polymer, receipt)
        assert caught.value.code == 'RECEPTOR_DISULFIDE_EVIDENCE'
    else:
        assert check_disulfide_evidence(record, scoring, polymer, receipt) == receipt


@pytest.mark.parametrize('element', ('F', 'Cl', 'Br', 'I'))
@pytest.mark.parametrize('chain', ('A', 'B'))
def test_monatomic_halides_cannot_be_omitted_by_cosolvent_or_chain_selection(element, chain):
    from aidd_docking.preparation.connectivity import component_class
    name = element.upper()
    ion = atom(6, name, name, chain, 21, (50., 1., 2.), element, het=True)
    source = ''.join([SG1, SG2, REF, ion]).encode()
    _, parsed, _ = scan_model(source, 1)
    assert component_class(parsed[-1:]) == 'monovalent_ion'
    selector = dict(SELECTOR, exclude_residues=[dict(
        instance=dict(chain=chain, number='21', insertion='', name=name), reason='reviewed cosolvent')])
    for value in (SELECTOR, selector):
        with pytest.raises(PreparationError, match='ion-specific scoring') as caught:
            select_complex(source, value)
        assert caught.value.code == 'INTAKE_COMPONENT'
    report, _ = classify([SG1, ion, link(SG1, ion)])
    assert report['stops'][0]['classification'] == 'ion_coordination'


@pytest.mark.parametrize('element', ('F', 'Cl', 'Br', 'I'))
def test_covalent_ligand_halogen_remains_in_ligand_graph(element):
    from aidd_docking.preparation.connectivity import component_class
    halogen = atom(4, element.upper(), 'REF', 'A', 20, (6.5, 0., 0.), element, het=True)
    source = ''.join([SG1, SG2, REF, halogen, 'CONECT    3    4\n']).encode()
    _, _, ref, edges, _ = select_complex(source, SELECTOR)
    assert component_class(ref) == 'other_component'
    assert edges == [(3, 4)]
    assert {a['element'] for a in ref} == {'C', element}


def test_empty_connectivity_report_has_same_shape_and_explicit_model():
    from aidd_docking.preparation.connectivity import receptor_connectivity
    rows = ['MODEL        2\n', SG1, SG2, 'ENDMDL\n']
    assert receptor_connectivity(rows, ['A']) == classify(rows, model=2)[0]
