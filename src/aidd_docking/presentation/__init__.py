"""Explicit, offline presentation of immutable result bundles; no import effects."""

def present(bundle, receptor, output, *, preparation_manifest=None):
    """Create a fresh presentation; never prepare, dock or recompute RMSD."""
    from .workflow import present as implementation
    return implementation(bundle, receptor, output, preparation_manifest=preparation_manifest)

def export_complexes(bundle, receptor, output, *, preparation_manifest=None):
    """Export a text-only all-rank complex series from a retained checked bundle."""
    from ._complexes import export_complexes as implementation
    return implementation(bundle,receptor,output,preparation_manifest=preparation_manifest)


__all__ = ["present", "export_complexes"]
