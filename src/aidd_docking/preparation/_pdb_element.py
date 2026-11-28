"""PDB element-column spelling only; no atom-name or chemistry inference."""
import re

_SYMBOLS = frozenset(('H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn '
    'Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu '
    'Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm '
    'Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og D T').split())


def pdb_element(column):
    """Known symbols, case-insensitive in the two PDB columns, not SDF/chemistry."""
    if type(column) is not str or len(column) != 2 or not re.fullmatch('[ A-Za-z]{2}',column):
        raise ValueError('Complete two-column PDB element field required')
    symbol = column.strip()
    if not re.fullmatch('[A-Za-z]{1,2}', symbol) or symbol.capitalize() not in _SYMBOLS:
        raise ValueError('Known explicit PDB element required; no atom-name fallback')
    return symbol.capitalize()
