"""Source-bound site intent and deterministic, atom-only preparation decisions.

No molecular toolkit, subprocess, model placement, pH assignment or extraction.
The existing repair-plan/validator/adapter owns every actual preparation operation.
"""
from dataclasses import replace
import math
import re

from aidd_docking.core.digests import sha256_bytes
from .contracts import PreparationError, digest, json_value
from .occupancy import checked_profile, UNOBSERVED_PROFILE
from .repair import (SiteContext, _parse, _selected, diagnose_receptor,
                     create_repair_plan, planned_additions)
from .site import (SiteDefinition, site_from_explicit, site_from_reference_ligand,
                   geometry_from_points, MIN_REFERENCE_MARGIN, MAX_REFERENCE_CONTACT,
                   BOUNDARY_TOLERANCE)


def refuse(code, message):
    raise PreparationError(code, message, stage='site_preparation')


def _anchors(atoms):
    return [{'residue':a['resid'], 'atom_name':a['name'], 'altloc':a['altloc'],
             'element':a['element'], 'xyz':list(a['xyz'])} for a in atoms if a['element']!='H']


def resolve_site(data, selector, *, reference=None, preparation=None, state_expansion=None):
    """Resolve ONE box on original coordinates; return portable, checked intent.

    Reference contains exact ASCII source text, format and declared frame. Keeping
    it in the request permits portable validation when it is not the docked ligand.
    Existing reference readers require one already-selected ligand; no complex
    extractor or arbitrary chain/model/altloc selection is introduced here.
    """
    selector = json_value(selector)
    if type(selector) is not dict:
        refuse('SITE_SELECTION', 'Supply a selector object')
    method = selector.get('method')
    required = {'method','frame_id','frame_source','confirmed'}
    extra = {'explicit':{'center','size'}, 'reference_ligand':{'padding'},
             'selected_residues':{'residues','padding'}}.get(method)
    if extra is None or set(selector)!=required|extra or type(selector['confirmed']) is not bool:
        refuse('SITE_SELECTION', 'Use explicit, reference_ligand or selected_residues with exact fields')
    _, residues, atoms, _, _ = _parse(data)
    options = dict(receptor_sha256=sha256_bytes(data),frame_id=selector['frame_id'],frame_source=selector['frame_source'])
    reference_normalization=None
    if reference is not None:
        if type(reference) is not dict or set(reference)!={'data','format','frame_id','frame_source'} or type(reference['data']) is not str:
            refuse('SITE_REFERENCE_FORMAT', 'Retain exact selected reference text/format/frame provenance')
        try: ref_bytes = reference['data'].encode('ascii')
        except UnicodeError: refuse('SITE_REFERENCE_FORMAT', 'Reference must be ASCII SDF V2000 or selected PDB')
        if reference['format']=='sdf':
            from .sdf_format import normalize_sdf_format
            ref_bytes,reference_normalization=normalize_sdf_format(ref_bytes)
        options.update(reference_data=ref_bytes,reference_format=reference['format'],
                       reference_frame_id=reference['frame_id'],reference_frame_source=reference['frame_source'])
    if method=='reference_ligand':
        if reference is None:
            refuse('SITE_REFERENCE_REQUIRED', 'Supply one selected original reference ligand, independently of the docked ligand')
        site = site_from_reference_ligand(padding=selector['padding'], **options)
    elif method=='selected_residues':
        ids = selector['residues']
        if (type(ids) is not list or not ids or any(type(r) is not str or not re.fullmatch(r'[A-Za-z0-9]:-?\d+[A-Za-z]?',r) for r in ids)
            or len(set(ids))!=len(ids)):
            refuse('SITE_SELECTION', 'Use unique exact chain:number[insertion] IDs, for example A:123B')
        if any(r not in residues for r in ids):
            refuse('SITE_SELECTION_MISSING', 'Selected residues need observed coordinates; absent IDs: '+str([r for r in ids if r not in residues]))
        selected = [a for a in atoms if a['resid'] in ids and a['element']!='H']
        if any(a['altloc'] for a in selected) or len({(a['resid'],a['name']) for a in selected})!=len(selected):
            refuse('SITE_SELECTION_AMBIGUOUS', 'Resolve selected-residue alternate coordinates before defining the site')
        center, _, size = geometry_from_points([a['xyz'] for a in selected],padding=selector['padding'])
        # Geometry remains explicit after selection. Selection/anchors stay in
        # intent, rather than falsely labeling protein atoms as a reference ligand.
        site = site_from_explicit(center,size,**options)
    else:
        site = site_from_explicit(selector['center'],selector['size'],**options)
    from aidd_docking.backends.vina import require_vina_grid_box
    try: require_vina_grid_box(site.size)
    except ValueError as exc: refuse('SITE_GRID_UNALIGNED',str(exc))
    heavy=[a['xyz'] for a in atoms if a['element']!='H']
    if not any(all(abs(p[i]-site.center[i])<=site.size[i]/2+BOUNDARY_TOLERANCE for i in range(3)) for p in heavy):
        refuse('SITE_NO_OVERLAP','Original selected receptor has no observed heavy atom in the fixed box; review site/frame input')
    if site.reference_coordinates:
        if min(math.dist(p,q) for p in heavy for q in site.reference_coordinates)>=MAX_REFERENCE_CONTACT:
            refuse('SITE_FRAME_MISMATCH','Original reference/receptor has no heavy contact strictly below6 A; proximity is not frame proof')
        if any(site.size[i]/2-abs(p[i]-site.center[i])<MIN_REFERENCE_MARGIN-BOUNDARY_TOLERANCE
               for p in site.reference_coordinates for i in range(3)):
            refuse('SITE_COVERAGE','Fixed site must cover original reference heavy atoms with existing2 A margin; no late resizing')
    prep = {'mode':'strict'} if preparation is None else preparation
    if type(prep) is not dict or prep.get('mode') not in ('strict','approved_plan','pocket_aware'):
        refuse('POCKET_POLICY', 'Declare strict, approved_plan or pocket_aware preparation')
    fields = {'mode','reason','altloc_choices'} if prep['mode']=='pocket_aware' else {'mode'}
    optional={'occupancy_profile','projection'} if prep['mode']=='pocket_aware' else set()
    if not fields<=set(prep)<=fields|optional or (prep['mode']=='pocket_aware' and
        (type(prep['reason']) is not str or not prep['reason'].strip() or type(prep['altloc_choices']) is not dict)):
        refuse('POCKET_POLICY', 'Pocket mode needs one recorded assumption/reason and explicit ambiguous-altloc choices')
    if 'projection' in prep:
        from .projection import _bound_option
        _bound_option(prep['projection'])
        if not selector['confirmed'] or method == 'selected_residues' or 'occupancy_profile' in prep:
            refuse('PROJECTION_SITE', 'Projection requires a confirmed explicit/reference-ligand grid and observed-only occupancy')
    checked_profile(prep.get('occupancy_profile'))
    if 'occupancy_profile' in prep and prep['occupancy_profile'] is None:
        refuse('REPAIR_OCCUPANCY_PROFILE','Omit an unselected profile; null is not an explicit opt-in')
    value = {'schema_id':'aidd-source-site-intent-v1','source_sha256':sha256_bytes(data),
             'source_coordinate_digest':digest({'atoms':_anchors(atoms)}),'selector':selector,
             'reference':reference,'site':site.to_dict(),'preparation':json_value(prep)}
    if reference_normalization is not None:
        value['reference_normalization']=reference_normalization
    if state_expansion is not None:
        from .receptor import validate_state_expansion
        validate_state_expansion(data,state_expansion)
        value['state_expansion']=json_value(state_expansion)
    return dict(value,self_digest=digest(value))


def validate_site_intent(data, intent):
    if type(intent) is not dict:
        refuse('SITE_INTENT_INVALID', 'Supply original source-bound site intent')
    try:
        rebuilt = resolve_site(data,intent['selector'],reference=intent['reference'],preparation=intent['preparation'],
                               state_expansion=intent.get('state_expansion'))
        if digest(intent)!=digest(rebuilt):
            refuse('SITE_INTENT_CHANGED', 'Original source, coordinates, frame, selector or fixed geometry changed')
        return SiteDefinition.from_dict(intent['site'])
    except (KeyError,TypeError) as exc:
        refuse('SITE_INTENT_INVALID', str(exc))


def site_context(data, intent):
    site = validate_site_intent(data,intent)
    return SiteContext(sha256_bytes(data),site.frame_id,site.reference_coordinates,site.center,site.size)


def _location(distance):
    boundary = distance['observed_box_signed_boundary_angstrom']
    if boundary is not None and boundary<=0: return 'inside'
    return {'near':'near','far':'distant','unknown':'unknown'}[distance['triage']]


def preparation_segments(diagnosis):
    """Single existing fragment-topology decision, also used by preset expansion."""
    breaks = {tuple(i['residues']) for i in diagnosis['issues'] if i['code']=='fragment_break'}
    segments=[]
    for chain_ids in diagnosis['chains'].values():
        segment=[]
        for resid in chain_ids:
            if segment and (segment[-1],resid) in breaks:
                segments.append(segment);segment=[]
            segment.append(resid)
        segments.append(segment)
    return segments


def _projected_inputs(data, intent, state, original):
    """Compile the outer site/observation contract into an atom-only scoring input."""
    from .projection import project
    site = validate_site_intent(data, intent)
    policy = dict(intent['preparation'])
    projection = project(data, original, policy.pop('projection'), site, state)
    expansion = intent.get('state_expansion')
    if expansion is not None:
        from .receptor import validate_state_expansion
        topology = preparation_segments(diagnose_receptor(data, site=site_context(data, intent),
                                                           altloc_choices=policy['altloc_choices']))
        validate_state_expansion(data, expansion, state=state, segments=topology)
    scoring_intent = resolve_site(projection.data, intent['selector'], reference=intent['reference'], preparation=policy)
    projected_site = validate_site_intent(projection.data, scoring_intent)
    if replace(projected_site, receptor_sha256=site.receptor_sha256) != site:
        refuse('PROJECTION_SITE', 'Projection must retain the exact original observed reference, frame and fixed box')
    return projection, scoring_intent


def projected_preparation(data, intent, state, original):
    projection, scoring_intent = _projected_inputs(data, intent, state, original)
    result = _plan_atom_preparation(projection.data, scoring_intent, projection.state)
    endpoint = projection.trace['endpoint']['residue']
    chain = endpoint.split(':')[0]
    if sum(segment[0].split(':')[0] == chain for segment in result['segments']) != 1:
        refuse('PROJECTION_BOUNDARY', 'The projected chain must form one supported continuous fragment')
    result['projection'] = projection.trace
    result['issues'].insert(0, {'code': 'terminal_stub', 'residues': [projection.trace['review']['residue'], endpoint],
                                'location': 'distant', 'action': projection.trace['policy'],
                                'reason': projection.trace['note']})
    return result, projection, scoring_intent


def plan_pocket_preparation(data, intent, state, *, original=None):
    if 'projection' not in intent['preparation']:
        return _plan_atom_preparation(data, intent, state)
    try:
        result, _, _ = projected_preparation(data, intent, state, original)
        return result
    except PreparationError as exc:
        return {'repair_plan': None, 'issues': [], 'blockers': [
            {'code': exc.code, 'message': str(exc), 'minimum_needed_input': str(exc)}]}


def _plan_atom_preparation(data, intent, state):
    """Static actionable table + an EXISTING executable v1 repair plan, or blockers.

    Never infer a missing loop's position, protonation or fragment-end charges.
    A caller must already supply the desired supported templates/state. The
    pocket policy records one assumption accepting unmodeled breaks; inability
    to satisfy backend chemistry remains a concrete input blocker at any distance.
    """
    context = site_context(data,intent)
    policy = intent['preparation']
    diagnosis = diagnose_receptor(data,site=context,altloc_choices=policy.get('altloc_choices'))
    rows=[]; blockers=[]; decisions={}
    def block(code,message): blockers.append({'code':code,'message':message,'minimum_needed_input':message})
    if type(state) is not dict or state.get('source_sha256')!=sha256_bytes(data):
        block('RECEPTOR_STATE_DIGEST','Bind the supplied receptor state to the exact original source SHA256')
    segments=preparation_segments(diagnosis)
    if intent.get('state_expansion') is not None:
        from .receptor import validate_state_expansion
        topology=segments if policy['mode']=='pocket_aware' else list(diagnosis['chains'].values()) if policy['mode']=='strict' else None
        validate_state_expansion(data,intent['state_expansion'],state=state,segments=topology)
    choices = policy.get('altloc_choices',{})
    alt_ids = {i['residues'][0] for i in diagnosis['issues'] if i['code']=='altloc'}
    if set(choices)-alt_ids:
        block('REPAIR_ALTLOC','Remove altloc choices for residues without an observed altloc issue')
    for issue in diagnosis['issues']:
        code=issue['code'];location=_location(issue['distance']);action='retain_with_limitations'
        reason='Retain original observed records; no pH inference, occupancy rewrite or model generation'
        decision={'disposition':'accept_unrepaired','reason':reason}
        if code in ('fragment_break','connection_unknown'):
            location='unknown'
            reason='Missing segment position/effects are unknown; observed flanks and sequence records are context only'
            action='retain_unmodeled_with_explicit_endpoints' if code=='fragment_break' else 'supply_connection_evidence'
            decision.update(treatment='charged_fragment_ends',reason=reason+'; '+policy.get('reason','no pocket-policy approval'))
        elif code=='missing_atoms':
            action='complete_backend_required_atoms';reason='Standard complete atom inventory is backend-required even outside the pocket'
            decision.update(disposition='repair',reason=reason)
        elif code=='occupancy' and 0 in issue['evidence']['values'] and policy.get('occupancy_profile')==UNOBSERVED_PROFILE:
            action='retain_zero_occupancy_unobserved_model'
            reason='Preserve supplied zero-occupancy model coordinates/IDs; not experimentally observed, no occupancy rewrite or loop generation'
            decision.update(treatment=UNOBSERVED_PROFILE,reason=reason+'; '+policy['reason'])
        elif code=='altloc':
            action='select_recorded_residue_altloc'
            label=choices.get(issue['residues'][0])
            if label is None and not issue['evidence']['tie']: label=issue['evidence']['preferred']
            if label is None and policy['mode']=='pocket_aware':
                block('REPAIR_ALTLOC','Choose one observed altloc explicitly for '+issue['residues'][0])
            decision.update(disposition='repair',altloc=label)
        elif code in ('nonstandard_chemistry','chemical_records','extra_atoms'):
            action='supply_supported_chemistry_and_connectivity'
            if code == 'chemical_records':
                first = issue['evidence']['findings'][0]
                reason = first['reason'] + ' ' + first['next_action']
            else:
                reason='Supply supported component and residue chemistry with explicit connectivity.'
        rows.append({'issue_id':issue['issue_id'],'code':code,'residues':issue['residues'],
            'location':location,'observed_flank_or_residue_location':_location(issue['distance']),
            'distance':issue['distance'],'evidence':issue['evidence'],'action':action,'reason':reason})
        decisions[issue['issue_id']]=decision
        if code in ('nonstandard_chemistry','chemical_records','extra_atoms','connection_unknown'):
            block('REPAIR_UNSUPPORTED', reason if code == 'chemical_records' else
                  code+': '+reason+'; residues '+str(issue['residues']))
    plan=None
    if policy['mode']=='pocket_aware' and not blockers:
        target={k:v for k,v in state.items() if k!='source_sha256'}
        # Point out exact fragment endpoint declarations rather than modifying
        # templates/charges inside execution to force a backend success.
        from .receptor import VARIANTS
        _,residues,_,_,_=_parse(data)
        for segment in segments:
            if len(segment)<2:
                block('REPAIR_SEGMENTS','Single-residue fragment '+str(segment)+' needs a supported dual-terminal state; no deletion/cap fallback')
            for idx,resid in enumerate(segment):
                name=residues[resid]['name'];prefix='N' if idx==0 else 'C' if idx==len(segment)-1 else ''
                allowed=sorted(prefix+x for x in VARIANTS.get(name,{name}))
                if target.get('templates',{}).get(resid) not in allowed:
                    block('REPAIR_STATE',resid+' requires an explicitly supplied endpoint/state template from '+str(allowed)+'; platform will not change its charge')
        if not blockers:
            try:
                plan=create_repair_plan(data,site=context,decisions=decisions,target_state=target,
                    reviewed_by='recorded-pocket-policy',review_reason=policy['reason'],segments=segments,
                    occupancy_profile=policy.get('occupancy_profile'))
                selected,_,_=_selected(data,plan)
                for resid,name in planned_additions(selected,plan):
                    rows.append({'issue_id':None,'code':'backend_atom_completion','residues':[resid],
                        'location':next((r['location'] for r in rows if resid in r['residues'] and r['code']=='missing_atoms'),'unknown'),
                        'action':'complete_backend_required_atoms','reason':'Explicit segment/template inventory requires '+name+' independent of pocket distance',
                        'atom_name':name})
            except PreparationError as exc: block(exc.code,str(exc))
    elif policy['mode']=='strict':
        from .receptor import inspect_receptor
        if not blockers:
            try: inspect_receptor(data,state)
            except PreparationError as exc: block(exc.code,str(exc))
        if not blockers and any(i['code']=='fragment_break' for i in diagnosis['issues']):
            block('REPAIR_GAP','Strict mode cannot turn a diagnosed fragment break into a continuous chain; supply explicit endpoint state and pocket policy/approved atom plan')
    return {'diagnosis_digest':diagnosis['self_digest'],'attention_buffer_angstrom':5.0,
        'attention_scope':'outside actual box; engineering triage only, not a second grid or physical cutoff',
        'issues':rows,'segments':segments,'repair_plan':plan,'blockers':blockers,
        'assumptions':[policy.get('reason','Strict or separately approved treatment'),
                       'Missing-segment coordinates/effects remain unknown; no loop was generated']}


def check_site_frame(data, intent, record, *, plan=None, pdbqt=None, mapping=None):
    """Compare original retained anchors, never translate or redetermine the box."""
    validate_site_intent(data,intent)
    selected=_selected(data,plan)[0] if plan is not None else data
    _,_,atoms,_,_=_parse(selected)
    before={(a['resid'],a['name']):a for a in atoms if a['element']!='H'}
    after={(f'{a.key[0]}:{a.key[1]}{a.key[2]}',a.key[3]):a for a in record.atoms}
    if len(before)!=len([a for a in atoms if a['element']!='H']) or not set(before).issubset(after):
        refuse('SITE_FRAME_CHANGED','Original heavy-atom anchors were removed or remain ambiguous')
    maximum=0.
    serialized={}
    if pdbqt is not None:
        from .meeko_adapter import parse_pdbqt
        parsed=parse_pdbqt(pdbqt)
        serialized={(f"{r['chain']}:{r['residue_number']}{r['insertion_code']}",r['atom_name']):parsed[r['pdbqt_serial']] for r in mapping}
    for key,atom in before.items():
        target=serialized[key] if pdbqt is not None else after[key]
        if target.element!=atom['element']:
            refuse('SITE_FRAME_CHANGED','Original anchor element changed')
        delta=max(abs(a-b) for a,b in zip(atom['xyz'],target.xyz));maximum=max(maximum,delta)
        if delta>.001000001:
            refuse('SITE_FRAME_CHANGED','Original source frame changed beyond existing0.001 A serialization tolerance; fixed box is never shifted')
    return {'source_sha256':sha256_bytes(data),'source_coordinate_digest':intent['source_coordinate_digest'],
            'site_intent_digest':intent['self_digest'],'retained_heavy_anchors':len(before),
            'max_axis_delta_angstrom':maximum,'tolerance_angstrom':.001,'box_recomputed':False}


def bind_fixed_site(data, intent, receptor_sha256):
    site=validate_site_intent(data,intent)
    return replace(site,receptor_sha256=receptor_sha256)
