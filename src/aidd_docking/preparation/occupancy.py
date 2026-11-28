"""Explicit retained unobserved-model evidence, not occupancy/coordinate repair."""
from __future__ import annotations

from .contracts import PreparationError, json_value
from ._keys import residue_key
from aidd_docking.core.digests import sha256_bytes

UNOBSERVED_PROFILE = 'retain_zero_occupancy_as_unobserved_model_v1'


def checked_profile(value):
    if value is not None and (type(value) is not str or value!=UNOBSERVED_PROFILE):
        raise PreparationError('REPAIR_OCCUPANCY_PROFILE','Select the supported unobserved-model profile explicitly')
    return value


def unobserved_inventory(data, profile):
    """Small uncertainty inventory; full prepared atom mapping remains separate."""
    if checked_profile(profile) is None:return None
    from .repair import _parse
    lines,residues,atoms,_,_=_parse(data)
    if any(a['occupancy']<0 or a['occupancy']>1 for a in atoms):
        raise PreparationError('REPAIR_OCCUPANCY','Occupancy must remain finite in0..1; profile never normalizes it')
    zero=[a for a in atoms if a['occupancy']==0]
    heavy=[a for a in zero if a['element']!='H']
    rows=[]
    for resid,residue in residues.items():
        group=[a for a in heavy if a['resid']==resid]
        zero_records=[a for a in zero if a['resid']==resid]
        if zero_records:
            total=sum(a['element']!='H' for a in residue['atoms'])
            rows.append({'residue':resid,'residue_name':residue['name'],'zero_heavy_atom_count':len(group),'zero_record_count':len(zero_records),
                         'pdb_heavy_atom_count':total,'all_pdb_heavy_atoms_zero_occupancy':len(group)==total})
    return {'profile':profile,'prepared_pdb_sha256':sha256_bytes(data),
            'coordinate_status':'supplied unobserved model positions; not experimentally observed geometry',
            'zero_occupancy_record_count':len(zero),'zero_occupancy_heavy_atom_count':len(heavy),
            'residues':rows,'atoms':[{'key':[a['resid'].split(':')[0],lines[a['line']][22:26].strip(),residues[a['resid']]['insertion'],a['name']],
                'pdb_serial':a['serial'],'element':a['element'],'xyz':list(a['xyz']),'occupancy':a['occupancy']} for a in heavy],
            'occupancy_encoded_in_pdbqt':False,'occupancy_normalized':False,'loop_generated':False}


def check_model_input(data, record):
    evidence=record.unobserved_model
    if evidence is not None and unobserved_inventory(data,evidence['profile'])!=evidence:
        raise PreparationError('UNOBSERVED_MODEL_INPUT_CHANGED','Meeko input lost/changed bound occupancy, identity or model coordinates',stage='receptor',blocked=False)


def adapter_model_evidence(record, mapping):
    evidence=record.unobserved_model
    if evidence is None:return None
    covered={tuple((r['chain'],r['residue_number'],r['insertion_code'],r['atom_name'])):r for r in mapping}
    keys=[tuple(a['key']) for a in evidence['atoms']]
    if any(k not in covered for k in keys):
        raise PreparationError('UNOBSERVED_MODEL_MAPPING','Every retained unobserved heavy atom needs its existing checked PDBQT correspondence',blocked=False)
    return {'profile':evidence['profile'],'input_pdb_sha256':evidence['prepared_pdb_sha256'],
            'zero_occupancy_heavy_atom_count':len(keys),'mapped_unobserved_heavy_atom_count':len(keys),
            'occupancy_encoded_in_pdbqt':False,
            'preservation':'heavy identity/coverage/coordinates checked by the standard receptor map; occupancy retained only in PDB/source metadata'}


def mapped_unobserved_model(record, mapping, *, source_sha256, site=None):
    if record.unobserved_model is None:return None
    from .repair import _distances, RepairPolicy
    evidence=json_value(record.unobserved_model)
    checked=adapter_model_evidence(record,mapping)
    covered={tuple((r['chain'],r['residue_number'],r['insertion_code'],r['atom_name'])):r for r in mapping}
    for atom in evidence['atoms']:atom['pdbqt_serial']=covered[tuple(atom['key'])]['pdbqt_serial']
    for row in evidence['residues']:
        group=[a for a in evidence['atoms'] if residue_key(*a['key'][:3])==row['residue']]
        distance=_distances(group,site,RepairPolicy())
        box=distance['observed_box_signed_boundary_angstrom'];ref=distance['observed_ligand_min_angstrom']
        row.update(model_reference_min_angstrom=ref,model_box_signed_boundary_angstrom=box,
                   pocket_local_model_uncertainty=None if box is None and ref is None else (box is not None and box<=0) or (ref is not None and ref<=4.0),
                   distance_scope='arithmetic on unobserved model positions; not evidence for actual segment position or a real contact')
    ids=[r['residue'] for r in evidence['residues']]
    local=[r['residue'] for r in evidence['residues'] if r['pocket_local_model_uncertainty']]
    warnings=[]
    if evidence['zero_occupancy_record_count']:
        warnings=['Retained zero-occupancy unobserved-model coordinates: '+', '.join(ids)+'; not experimentally observed or resolved geometry.']
        if local:warnings.append('Pocket-local unobserved receptor model uncertainty: '+', '.join(local)+'; contacts and poses depend on these supplied hypothetical positions.')
        if any(r['pocket_local_model_uncertainty'] is None for r in evidence['residues']):
            warnings.append('Pocket locality is not assessed without usable source-site geometry; unknown is not evidence for remoteness.')
        warnings.append('PDBQT does not preserve occupancy evidence; original/derived PDB and checked uncertainty metadata retain it.')
    evidence.update(source_sha256=source_sha256,preservation=checked,warnings=warnings)
    return evidence
