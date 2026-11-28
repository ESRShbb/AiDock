"""No native rendering, preparation, or docking."""
import pytest
from aidd_docking.presentation.figure import labels, export


def test_partial_labels_preserve_exact_omissions():
    rows = {str(n): dict(chain='A', resname='ASP', number=n, insertion='',
                        source_TER_segment=1, source_model=1) for n in [3, 30]}
    items = [dict(annotation_id=k, source_link={'residue_key': k}) for k in rows]
    plan = dict(items={'tags': items}, placement_audit={'tags': {'3': {'status':'PLACED'}}})
    assert labels(dict(residues=rows, key_residue_keys=list(rows)), plan) == ([items[0]], ['A:ASP30'])


def test_missing_source_never_creates_destination(tmp_path):
    dest = tmp_path/'figure'
    with pytest.raises((ValueError, OSError)):
        export(tmp_path/'missing', 1, dest)
    assert not dest.exists()
