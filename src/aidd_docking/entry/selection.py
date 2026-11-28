"""Light, optional upstream selection bookkeeping; never a structure selector."""
from __future__ import annotations

from ._io import binding, plain_path

POLICIES=('chains','water','altloc','occupancy')


def selection_record(receptor, base):
    """Retain a supplied short treatment declaration; unknown stays unknown.

    Input path/hash bindings are mandatory integrity when supplied. Ancillary
    policy/change descriptions are optional and cannot authorize chemistry.
    No full original-to-selected atom table is generated here.
    """
    selected={'path':receptor['path'],'sha256':receptor['sha256']}
    record={'schema_id':'aidd-input-selection-v1','selected':selected,'original':None,
            'policy':{key:'unknown' for key in POLICIES},'chemical_changes':None,
            'status':'not_assessed','warnings':['Upstream selection/treatment was not supplied; no original lineage is inferred'],
            'change_evidence':'caller-declared treatment only, not independently reconstructed or permission to perform conversions'}
    declaration=receptor.get('provenance')
    if declaration is None:return record,None
    if type(declaration) is not dict:
        record['warnings']=['Optional receptor.provenance is not a table; selection bookkeeping not assessed']
        return record,None
    original=None
    if 'original_path' in declaration or 'original_sha256' in declaration:
        # These are real input identity claims: missing/malformed/mutated inputs
        # must NOT become a soft bookkeeping warning.
        from .config import signature, keys
        keys({k:v for k,v in declaration.items() if k.startswith('original_')},
             {'original_path','original_sha256'},label='receptor.provenance original binding')
        signature(declaration['original_sha256'])
        path=plain_path(declaration['original_path'],base)
        original=binding(path,'receptor_original',declaration['original_sha256'])
        record['original']={k:original[k] for k in ('path','sha256','size_bytes')}
    policy=declaration.get('policy',{})
    changes=declaration.get('chemical_changes')
    if (set(declaration)-{'original_path','original_sha256','policy','chemical_changes'} or
        type(policy) is not dict or set(policy)-set(POLICIES) or
        any(type(v) is not str or not v.strip() for v in policy.values()) or
        type(changes) is not list or len(changes)>32 or
        any(type(c) is not dict or set(c)!={'target','action','reason'} or
            any(type(v) is not str or not v.strip() or len(v)>1024 for v in c.values()) for c in changes)):
        record['warnings']=['Optional selection policy/change list is incomplete or unsupported; bookkeeping not assessed']
        return record,original
    record.update(policy={k:policy.get(k,'unknown') for k in POLICIES},chemical_changes=changes,
                  status='recorded_declaration',warnings=[])
    if not all(k in policy for k in POLICIES):
        record['warnings'].append('Some upstream selection policy fields are unknown')
    return record,original
