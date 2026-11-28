"""Shared residue identifiers without changing the existing plan-key format."""


def residue_key(chain_id: str, resnum: str, insertion_code: str | None) -> str:
    """Normalize absent/blank insertion codes while preserving real codes."""
    return f'{chain_id}:{resnum}{(insertion_code or "").strip()}'


# Each block is one allowed permutation. Ring pairs must swap together.
EQUIVALENT_ATOM_BLOCKS = {
    'C_TERMINUS': ((('O', 'OXT'),),),
    'ASP': ((('OD1', 'OD2'),),),
    'GLU': ((('OE1', 'OE2'),),),
    'ARG': ((('NH1', 'NH2'),),),
    'PHE': ((('CD1', 'CD2'), ('CE1', 'CE2')),),
    'TYR': ((('CD1', 'CD2'), ('CE1', 'CE2')),),
}


def equivalent_atom_blocks(residue_name: str, template: str):
    """Only declared charged termini and standard symmetric sidechains qualify.

    Protonated ASH/GLH sidechain oxygens are not interchangeable. The C-terminal
    carboxylate remains eligible independently of its residue's sidechain state.
    """
    blocks = []
    # Validated templates use one terminal prefix; CYS itself is not C-terminal.
    if template.startswith('C') and template[1:] in {
        residue_name, 'HID', 'HIE', 'HIP', 'CYX', 'ASH', 'GLH', 'LYN'
    }:
        blocks.extend(EQUIVALENT_ATOM_BLOCKS['C_TERMINUS'])
    if template in (residue_name, 'N'+residue_name, 'C'+residue_name):
        blocks.extend(EQUIVALENT_ATOM_BLOCKS.get(residue_name, ()))
    return blocks
