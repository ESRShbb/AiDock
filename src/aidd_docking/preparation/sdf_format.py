"""One bytes-only formatting repair; no molecule writer, chemistry or side effects."""
from __future__ import annotations

import math
import re

from aidd_docking.core.digests import sha256_bytes
from .contracts import PreparationError


def normalize_sdf_format(data):
    """Return bytes and optional provenance, changing ONLY a missing V2000 marker.

    Do not repair counts, atom/bond fields, state, coordinates, properties or record
    selection. Byte identity outside the counts line is the conservation proof.
    Downstream chemical readers/validators remain responsible for chemistry.
    """
    def refuse(message):
        raise PreparationError('SDF_FORMAT_AMBIGUOUS', message, stage='input_normalization')
    if type(data) is not bytes:
        refuse('Supply exact SDF bytes')
    rows=data.splitlines(keepends=True)
    if len(rows)<4:
        return data,None  # Not the known defect; existing reader diagnoses it.
    line=rows[3]; body=line.rstrip(b'\r\n')
    if b'V2000' in body or b'V3000' in body:
        return data,None  # Existing readers retain their original format support.
    if not re.fullmatch(rb' *\d+ *',body[:3]) or not re.fullmatch(rb' *\d+ *',body[3:6]):
        return data,None  # Unknown header is not silently repaired.
    if data.count(b'$$$$')!=1 or data.split(b'$$$$',1)[1].strip():
        refuse('Require exactly one terminated SDF record; never choose a first record')
    try:
        if len(body)<30 or len(body)>34 or body[33:].strip():
            raise ValueError('Counts line must be the unmarked fixed-width V2000 form')
        fields=[body.ljust(33)[i:i+3] for i in range(0,33,3)]
        if any(not re.fullmatch(rb' *\d+',x) for x in fields):
            raise ValueError('Counts fields must be unambiguous nonnegative integers')
        count,bonds=map(int,fields[:2])
        if not 1<=count<=999 or not 0<=bonds<=999 or len(rows)<5+count+bonds:
            raise ValueError('Incomplete atom/bond table')
        for atom in rows[4:4+count]:
            if len(atom.rstrip(b'\r\n'))<34 or not re.fullmatch(rb'[A-Z][a-z]?',atom[31:34].strip()):
                raise ValueError('Unsupported atom-field layout')
            if not all(math.isfinite(float(atom[a:b])) for a,b in ((0,10),(10,20),(20,30))):
                raise ValueError('Nonfinite coordinate')
        for bond in rows[4+count:4+count+bonds]:
            a,b,order=(int(bond[i:i+3]) for i in (0,3,6))
            if not (1<=a<=count and 1<=b<=count and a!=b and 1<=order<=4):
                raise ValueError('Invalid V2000 bond record; no bond guessing')
        tail=[r.rstrip(b'\r\n') for r in rows[4+count+bonds:]]
        if tail.count(b'M  END')!=1 or any(not r.startswith(b'M  ') for r in tail[:tail.index(b'M  END')]):
            raise ValueError('Unresolved connection-table boundary')
        newline=line[len(body):]
        normalized_line=body[:33].ljust(33)+b' V2000'+newline
        normalized=b''.join(rows[:3]+[normalized_line]+rows[4:])
        record={'schema_id':'aidd-sdf-format-v1','operation':'insert_missing_V2000_marker',
                'source_sha256':sha256_bytes(data),'normalized_sha256':sha256_bytes(normalized),
                'source_size_bytes':len(data),'normalized_size_bytes':len(normalized),
                'source_counts_line':line.decode('ascii'),'normalized_counts_line':normalized_line.decode('ascii'),
                'atom_count':count,'bond_count':bonds,'atom_correspondence':'same zero-based index; no insertion/deletion/reordering',
                'preserved':'all bytes outside counts line, including graph/charge/stereo fields, coordinates, record and properties'}
        return normalized,record
    except (ValueError,OverflowError,UnicodeError,IndexError) as exc:
        refuse(str(exc))


def check_normalized_sdf(original, normalized, record):
    expected,provenance=normalize_sdf_format(original)
    if expected!=normalized or provenance!=record:
        raise PreparationError('SDF_FORMAT_CHANGED','Normalized bytes/provenance differ from the sole permitted marker insertion',stage='input_normalization')
