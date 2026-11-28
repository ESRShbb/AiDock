"""Explicit CIP labeling on copies; no global perception toggle or geometry change."""
from __future__ import annotations

ACCURATE_CIP = 'rdkit_accurate_cip_v1'
LEGACY_CIP = 'rdkit_legacy_cip_v1'
MAX_CIP_ITERATIONS = 100000


def accurate_cip_copy(molecule):
    from rdkit import Chem
    from rdkit.Chem import rdCIPLabeler
    mol=Chem.Mol(molecule)
    bonds=[(bond.GetStereo(),tuple(bond.GetStereoAtoms())) for bond in mol.GetBonds()]
    for item in list(mol.GetAtoms())+list(mol.GetBonds()):
        for key in ('_CIPCode','_CIPRank'):
            if item.HasProp(key):item.ClearProp(key)
    try:
        rdCIPLabeler.AssignCIPLabels(mol,maxRecursiveIterations=MAX_CIP_ITERATIONS)
    except RuntimeError as exc:
        # RDKit's C++ MaxIterationsExceeded translator exposes this exact
        # built-in RuntimeError, not a public Python exception subclass.
        # Classify only at its source; never reinterpret unrelated failures.
        if type(exc) is not RuntimeError or exc.args != ('Max Iterations Exceeded in CIP label calculation',):
            raise
        from .contracts import PreparationError
        error = PreparationError('LIGAND_CIP_BUDGET', 'Accurate CIP exceeded the unchanged 100000-iteration budget; no fallback')
        error.evidence = {'algorithm': 'rdkit.Chem.rdCIPLabeler.AssignCIPLabels',
                          'max_recursive_iterations': MAX_CIP_ITERATIONS,
                          'native_type': type(exc).__name__, 'native_message': str(exc)}
        raise error from exc
    # RDKit's accurate Sp2Bond labeler writes E/Z to the bond _CIPCode but
    # changes its enum to carrier-relative CIS/TRANS. Preserve the input
    # representation/anchors as well as its physical stereo; consumers read the
    # accurate bond label rather than assuming that CIS always means Z.
    for bond,(stereo,anchors) in zip(mol.GetBonds(),bonds):
        if tuple(bond.GetStereoAtoms())!=anchors:
            if len(anchors)!=2:
                raise ValueError('Accurate CIP changed undeclared bond stereo anchors')
            bond.SetStereoAtoms(*anchors)
        bond.SetStereo(stereo)
    return mol


def atom_labels(molecule, *, method=ACCURATE_CIP):
    if method==ACCURATE_CIP:
        mol=accurate_cip_copy(molecule)
        return {a.GetIdx():a.GetProp('_CIPCode') for a in mol.GetAtoms() if a.HasProp('_CIPCode')}
    if method==LEGACY_CIP:
        from rdkit import Chem
        mol=Chem.Mol(molecule)
        for atom in mol.GetAtoms():
            for key in ('_CIPCode','_CIPRank'):
                if atom.HasProp(key):atom.ClearProp(key)
        # Explicit per-call historical interpretation, not accept-either-label.
        return dict(Chem.FindMolChiralCenters(mol,force=True,includeUnassigned=False,
                        includeCIP=True,useLegacyImplementation=True))
    raise ValueError('Unsupported stereo_method; use '+ACCURATE_CIP+' or '+LEGACY_CIP)


def cip_metadata():
    from rdkit import rdBase
    return {'method':ACCURATE_CIP,'algorithm':'rdkit.Chem.rdCIPLabeler.AssignCIPLabels',
            'rdkit_version':rdBase.rdkitVersion,'max_recursive_iterations':MAX_CIP_ITERATIONS,
            'scope':'labels recomputed on a copy; not experimental absolute-configuration authentication'}
