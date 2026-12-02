"""Compile explicit complex selectors into the existing entry contracts only."""
from __future__ import annotations

from copy import deepcopy
from pathlib import Path

from ._io import EntryError, binding, plain_path, read_file, recheck_binding, sha


def resolve_complex(payload, path, raw, *, mapped=None):
    from .config import _resolve, keys, signature, SITE_FIRST_SCHEMA
    from aidd_docking.preparation.intake import select_complex
    p=deepcopy(payload);complex_=p.pop('complex')
    keys(p,{'schema','job','receptor','ligand','repair','site','vina','limitations'},
         {'authorization','reference'},label='config')
    if type(p['ligand']) is not dict or type(p['site']) is not dict:
        raise EntryError('ENTRY_CONFIG_INVALID','ligand and site must be configuration tables')
    if p.get('schema')!=SITE_FIRST_SCHEMA:
        raise EntryError('ENTRY_CONFIG_INVALID','Original-complex intake uses site-first v2; existing separate-input v1 remains unchanged')
    keys(complex_,{'model','chains','reference','reference_altloc','dry_receptor','exclude_residues','authority'},label='complex')
    keys(complex_['authority'],{'path','sha256'},label='complex.authority')
    receptor=p.get('receptor',{});ligand=p.get('ligand',{})
    keys(receptor,{'path','sha256','selection','state'},label='complex receptor')
    if receptor['selection']!='complex_protein':raise EntryError('ENTRY_SELECTION_REVIEW','Complex intake requires receptor.selection=complex_protein')
    signature(receptor['sha256']);signature(complex_['authority']['sha256'])
    source=plain_path(receptor['path'],path.parent);authority=plain_path(complex_['authority']['path'],path.parent)
    originals=[binding(source,'complex_source',receptor['sha256']),binding(authority,'complex_authority',complex_['authority']['sha256'])]
    selector={k:v for k,v in complex_.items() if k!='authority'}
    source_bytes=recheck_binding(originals[0]);authority_bytes=recheck_binding(originals[1])
    selected,preview,_,_,record=select_complex(source_bytes,selector)
    if (type(receptor['state']) is not dict or receptor['state'].get('source_sha256')!=receptor['sha256'] or
        receptor['state'].get('chains')!=complex_['chains']):
        raise EntryError('ENTRY_CONFIG_INVALID','Declared receptor state must bind original complex SHA and exactly the selected chains')
    receptor.update(path='inputs/receptor.pdb',sha256=sha(selected),selection='selected_protein')
    receptor['state']['source_sha256']=sha(selected)
    redock=ligand.get('selection')=='complex_reference'
    virtual={'receptor':selected,'reference':preview}
    if 'reference' in p:raise EntryError('ENTRY_CONFIG_INVALID','Complex reference is selected by complex.reference, not a second independent reference table')
    if redock:
        keys(ligand,{'path','sha256','source_intent','selection','state'},label='complex_reference ligand')
        if (plain_path(ligand['path'],path.parent)!=authority or ligand['sha256']!=complex_['authority']['sha256'] or
            ligand['source_intent']!='sdf_3d_trusted'):
            raise EntryError('ENTRY_CONFIG_INVALID','Redocking ligand must bind exactly the declared authority SDF with trusted original-coordinate intent')
        virtual['ligand']=authority_bytes
        ligand.update(path='inputs/ligand.sdf',selection='single_molecule')
    frame=p.get('site',{}).get('frame_id');frame_source=p.get('site',{}).get('frame_source')
    p['reference']={'path':'inputs/reference.pdb','sha256':sha(preview),'format':'pdb','frame_id':frame,
                    'frame_source':'Selected original complex '+originals[0]['sha256']+'; '+str(frame_source)}
    mapping=None
    if mapped is not None:
        sdf,mapping=mapped;virtual['reference']=sdf
        p['reference'].update(path='inputs/reference.sdf',sha256=sha(sdf),format='sdf')
        if redock:
            virtual['ligand']=sdf;ligand['sha256']=sha(sdf)
            ligand['state']=dict(ligand['state'],source_sha256=sha(sdf),stereo=mapping['output_stereo'],stereo_method='rdkit_accurate_cip_v1')
    metadata={'selection':record,'authority':originals[1],'source':originals[0],'redocking_ligand':redock,
              'mapping':mapping,'chemical_assessment':'not_assessed' if mapping is None else 'authority_graph_and_coordinate_stereo_checked',
              'declaration':deepcopy(payload),'logical_paths':'generated roles are relative to the future owned run, not existing files'}
    return _resolve(p,path,raw,_generated=virtual,_intake=metadata,_originals=originals,_complex_bytes=source_bytes)


def materialize_complex(cfg):
    """Return checked bytes + effective config. Caller owns all writes and guards."""
    from aidd_docking.preparation.intake import select_complex, map_reference
    from aidd_docking.preparation.ligand import inspect_ligand
    from aidd_docking.preparation.sdf_format import normalize_sdf_format
    from ._io import recheck_binding
    ctx=cfg['complex_intake'];source=recheck_binding(ctx['source']);authority=recheck_binding(ctx['authority'])
    selector=ctx['selection']['selectors'];receptor,preview,atoms,edges,record=select_complex(source,selector)
    if record!=ctx['selection']:raise EntryError('ENTRY_INPUT_CHANGED','Complex selection changed before materialization',stage='inputs')
    if ctx['redocking_ligand']:
        # Validate the caller's original authority declaration before remapping
        # atom indices; never replace a wrong declared state with computed labels.
        original=ctx['declaration']['ligand']['state']
        from aidd_docking.preparation.ligand import _chem
        import io
        normalized,_=normalize_sdf_format(authority);Chem=_chem()
        mols=list(Chem.ForwardSDMolSupplier(io.BytesIO(normalized),sanitize=True,removeHs=False,strictParsing=True))
        if len(mols)!=1 or mols[0] is None:raise EntryError('INTAKE_AUTHORITY','Single authority SDF required',stage='inputs')
        inspect_ligand(normalized,'sdf_3d_trusted' if mols[0].GetConformer().Is3D() else 'sdf_2d',
            declared_stereo=original['stereo'],declared_stereo_method=original.get('stereo_method'))
    sdf,mapping=map_reference(authority,atoms,edges)
    effective=resolve_complex(ctx['declaration'],Path(cfg['config_path']),read_file(cfg['config_path']),mapped=(sdf,mapping)).data
    if 'site_intent' in cfg:
        old=cfg['site_intent']['site'];new=effective['site_intent']['site']
        if any(old[k]!=new[k] for k in ('center','size','raw_size','expanded_axes')):
            raise EntryError('INTAKE_SITE_CHANGED','Mapped reference must retain the exact one confirmed box/center',stage='inputs')
    files={'receptor.pdb':receptor,'reference.sdf':sdf,'reference_selected.pdb':preview}
    if ctx['redocking_ligand']:files['ligand.sdf']=sdf
    return effective,files
