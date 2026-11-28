"""Private PyMOL-only worker. Importing the package never starts this worker."""
import copy
import hashlib
import json
import math
import os
from pathlib import Path
import runpy
import struct
import sys
import time
import traceback

ANNOTATION_PRESET={
    'version':'pocket-callouts-1','text_px':24,'tag_px':36,'legend_line_px':32,'legend_row_gap_px':12,
    'text_color':'black','outline_color':'white','label_shadow_mode':0,'label_position':[0,0,0],
    'glyph_width_em_proxy':0.6,'text_height_em_proxy':1.2,'edge_px':32,
    'tag_box_px':[84,46],'tag_gap_px':16,'molecular_extent_padding_px':16,'grid_step_px':[112,64],
    'callout_top_px':160,'callout_bottom_inset_px':160,'callout_right_inset_from_plot_px':160,
    'legend_left_from_plot_px':-120,'legend_top_px':200,'legend_right_inset_px':32,
    'header_y_px':[48,86,124],'footer_bottom_offsets_px':[120,84,48],
    'front_plane_inset_A':1.0,'leader_radius_px':2.5,'leader_rgb':[0.08,0.08,0.08],
    'max_grid_candidates':512,'max_obstacle_atoms':100000,'max_tags':64,'max_plan_comparisons':2000000
}

# A separate private display preset, selected explicitly AFTER camera scoring.
# Legacy callouts and their frozen tests remain the default legacy path.
DIRECT_RESIDUE_PRESET={**ANNOTATION_PRESET,
    'version':'direct-residue-1','tag_px':26,'tag_gap_px':8,
    'direct_gap_px':8,'direct_jitter_px':24,'direct_max_center_px':128,
    'direct_max_source_gap_px':24,'direct_ambiguity_margin_px':6,
    'direct_box_padding_px':12,'direct_stick_padding_px':6,'direct_max_candidates':12}

DIRECT_FOOTPRINT_PRESET={**DIRECT_RESIDUE_PRESET,
    'version':'direct-residue-footprint-2','candidate_method':'own-footprint-edges-1'}


def footprint_display(display):
    return type(display) is dict and display.get('version')=='direct-residue-footprint-plan-2'


def direct_display(display):
    return type(display) is dict and display.get('version') in ('direct-residue-plan-1','direct-residue-footprint-plan-2')


def need(ok,message):
    if not ok:raise ValueError(message)
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def edge_set(edges):return sorted((min(b['a'],b['b']),max(b['a'],b['b']),b['order']) for b in edges)


def _camera_json(value):
    if type(value) is float and not math.isfinite(value):return {'nonfinite':'NaN' if math.isnan(value) else '+Inf' if value>0 else '-Inf'}
    if type(value) in (str,int,float,bool) or value is None:return value
    if type(value) in (list,tuple):return [_camera_json(x) for x in value]
    if type(value) is dict:return {k:_camera_json(v) for k,v in value.items()}
    return {'unsupported_type':type(value).__name__}


def _numeric_view(view):
    try:return type(view) in (list,tuple) and len(view)==18 and all(type(x) in (int,float) and math.isfinite(x) for x in view)
    except OverflowError:return False
def _finite_camera_scalar(value):
    try:return type(value) in (int,float) and math.isfinite(value)
    except OverflowError:return False


class CameraLog:
    """Persist unmodified native evidence BEFORE applying unchanged gates."""
    def __init__(self,cmd,run,mode,canonicalize,fov):
        need(mode in ('build','reopen','synthetic'),'Invalid camera log mode')
        self.cmd,self.canonicalize,self.fov=cmd,canonicalize,fov
        self.path=Path(run)/(mode+'-camera.json');need(not self.path.exists(),'Camera diagnostics already exist; no retry')
        self.records=[];self.flush()

    def flush(self):
        raw=json.dumps(_camera_json({'tolerance':1e-6,'all_fields':18,'observed_values_normalized':False,'records':self.records}),indent=2,allow_nan=False)+'\n'
        temp=self.path.with_name(self.path.name+'.tmp');temp.write_text(raw);os.replace(temp,self.path)

    def capture(self,stage,requested,canonical,native_reference=None,*,enforce=True):
        record={'stage':stage,'raw_requested':list(requested),'canonical_requested':list(canonical),'native_reference':native_reference,'actual':None,'orthoscopic':None,'field_of_view':None}
        try:record['actual']=list(self.cmd.get_view())
        except Exception as exc:record['view_read_error']=type(exc).__name__+': '+str(exc)
        for name in ('orthoscopic','field_of_view'):
            try:record[name]=self.cmd.get_setting_float(name)
            except Exception as exc:record[name+'_read_error']=type(exc).__name__+': '+str(exc)
        actual=record['actual'];valid=_numeric_view(actual) and _numeric_view(canonical)
        record['actual_minus_raw']=[x-y for x,y in zip(actual,requested)] if valid and _numeric_view(requested) else None
        record['actual_minus_canonical']=[x-y for x,y in zip(actual,canonical)] if valid else None
        record['actual_minus_native_reference']=[x-y for x,y in zip(actual,native_reference)] if valid and _numeric_view(native_reference) else None
        record['matrix_match']=bool(valid and view_equal(actual,canonical))
        record['native_reference_match']=None if native_reference is None else bool(valid and _numeric_view(native_reference) and view_equal(actual,native_reference))
        o,f=record['orthoscopic'],record['field_of_view']
        record['orthoscopic_match']=type(o) in (int,float) and o==1
        record['fov_match']=_finite_camera_scalar(f) and abs(f-self.fov)<=1e-6
        record['pass']=record['matrix_match'] and record['orthoscopic_match'] and record['fov_match'] and record['native_reference_match'] is not False
        record['mismatch_indices']=[i for i,(x,y) in enumerate(zip(actual,canonical)) if abs(x-y)>1e-6] if valid else None
        self.records.append(record);self.flush()
        if enforce:need(record['pass'],'Camera contract failed at '+stage+'; full raw/canonical/native/settings diagnostics retained')
        return actual

    def set(self,stage,requested,planned):
        canonical=None
        try:
            canonical=self.canonicalize(requested)
            need(_numeric_view(planned) and list(planned)==canonical,'Planned view is not the canonical request used for layout')
        except Exception as exc:
            self.records.append({'stage':stage,'raw_requested':requested,'canonical_requested':canonical,'planned':planned,'actual':None,'set_view_attempted':False,'pass':False,'request_error':type(exc).__name__+': '+str(exc)})
            self.flush();raise
        try:self.cmd.set_view(list(canonical))
        except Exception as exc:
            self.capture(stage,requested,canonical,enforce=False)
            self.records[-1].update({'pass':False,'set_view_error':type(exc).__name__+': '+str(exc)});self.flush();raise
        return self.capture(stage,requested,canonical)


def binding_checks(packet):
    for name,row in packet['bindings'].items():
        p=Path(name);need(not any(a.is_symlink() for a in (p,*p.parents)) and p.is_file(),'Unsafe bound path')
        need(p.stat().st_size==row['size_bytes'] and sha(p)==row['sha256'],'Bound bytes changed: '+name)


def validate_object(cmd,name,expected,edges,packet,ligand=False):
    model=cmd.get_model(name,1);need(len(model.atom)==len(expected),name+' atom count')
    for i,(a,s) in enumerate(zip(model.atom,expected)):
        need(a.symbol==s['element'] and len(a.coord)==3 and all(math.isfinite(x) and abs(x-y)<=packet['rules']['xyz_tolerance_A'] for x,y in zip(a.coord,s['xyz'])),name+' indexed element/XYZ')
        if ligand:need(int(a.formal_charge)==s['formal_charge'],name+' ligand charge')
        else:
            r=packet['residues'][s['residue_key']]
            need((int(a.id),a.name,a.resn,a.chain,a.resi,a.alt,a.segi,bool(a.hetatm))==(s['serial'],s['name'],s['resname'],r['chain'],str(r['number'])+r['insertion'],s['altloc'],packet['source_segi'][str(s['serial'])],s['record']=='HETATM'),name+' original identity')
            need(abs(a.q-s['occupancy'])<=1e-6,name+' occupancy')
    actual=[{'a':b.index[0] if ligand else expected[b.index[0]]['serial'],'b':b.index[1] if ligand else expected[b.index[1]]['serial'],'order':b.order if ligand or b.order!=4 else 1.5} for b in model.bond]
    need(edge_set(actual)==edge_set(edges),name+' literal graph')
    need(cmd.count_states(name)==1,name+' extra states')
    return {'atoms':len(model.atom),'bonds':len(model.bond)}


def validate_display_tags(cmd,packet,display):
    """Same original XYZ tolerance; named display endpoints/source, never scored offsets."""
    need(display['status']=='READY','Display annotation plan not complete')
    expected=display['tags_by_id'];scored=packet['layout']['selected']['tags']
    need(set(expected)==set(label_ids('tags',len(scored))),'Wrong declared display tag inventory')
    for identifier,tag in zip(label_ids('tags',len(scored)),scored):
        target=expected[identifier]
        text=direct_residue_texts(packet)[tag['key']] if direct_display(display) else tag['tag']
        fields={'annotation_id':identifier,'tag':text,'residue_key':tag['key'],'source_residue':packet['residues'][tag['key']],
                'source_anchor_xyz':tag['xyz'],'camera_scoring_label_xyz':tag['label_xyz']}
        need(all(_display_exact(target.get(k),v) for k,v in fields.items()),'Crossed/stale display ID or source residue linkage: '+identifier)
    if not expected:return
    model=cmd.get_model('tags');need(len(model.atom)==len(expected),'Tag anchors changed')
    names=[a.name for a in model.atom]
    need(all(type(name) is str for name in names) and len(set(names))==len(names) and set(names)==set(expected),'Missing/duplicate/swapped native display tag IDs')
    for atom in model.atom:
        endpoint=expected[atom.name]['display_xyz']
        need(len(atom.coord)==3 and type(endpoint) in (list,tuple) and len(endpoint)==3 and all(type(x) in (int,float) and math.isfinite(x) and abs(x-y)<=.0001 for x,y in zip(atom.coord,endpoint)),'Tag-to-source intended display endpoint changed: '+atom.name)


def validate_all(cmd,packet,display):
    names=['rec','lig','surface_rec']+['cartoon_%03d'%i for i in range(len(packet['fragments']))]
    annotations=['annotations']+(['tags'] if packet['layout']['selected']['tags'] else [])
    need(set(cmd.get_names_of_type('object:molecule'))==set(names+annotations),'Unexpected molecular/annotation objects')
    need(set(cmd.get_names('objects'))==set(names+annotations+(['tag_leaders'] if packet['layout']['selected']['tags'] and not direct_display(display) else [])),'Unexpected nonmolecular object')
    result={'rec':validate_object(cmd,'rec',packet['atoms'],packet['receptor_edges'],packet),
            'lig':validate_object(cmd,'lig',packet['pose']['atoms'],packet['ligand_mol_edges'],packet,True),
            'surface_rec':validate_object(cmd,'surface_rec',packet['atoms'],packet['receptor_edges'],packet)}
    for i,fragment in enumerate(packet['fragments']):
        serials={n for k in fragment for n in packet['residues'][k]['serials']}
        atoms=[a for a in packet['atoms'] if a['serial'] in serials];edges=[e for e in packet['receptor_edges'] if e['a'] in serials and e['b'] in serials]
        name='cartoon_%03d'%i;result[name]=validate_object(cmd,name,atoms,edges,packet)
    actual={a.id for a in cmd.get_model('key_residues').atom}
    need(actual==set(packet['key_serials']),'Wrong exact event-residue membership')
    validate_display_tags(cmd,packet,display)
    result['annotation_objects_not_molecular_evidence']=annotations
    return result


def scene_state(cmd,name,packet):
    enabled=sorted(cmd.get_names('objects',enabled_only=1));state={'enabled':enabled,'key_sticks':cmd.count_atoms('rec and rep sticks'),'ligand_sticks':cmd.count_atoms('lig and rep sticks')}
    need(state['ligand_sticks']==len(packet['pose']['atoms']),'Missing ligand sticks')
    need(state['key_sticks']==(len(packet['key_serials']) if name=='Pocket' else 0),'Wrong event-residue scene')
    need(('surface_rec' in enabled)==(name=='Pocket'),'Wrong surface scene')
    need(all((('cartoon_%03d'%i) in enabled)==(name=='Overview') for i in range(len(packet['fragments']))),'Opaque cartoon in Pocket / absent Overview')
    if 'annotations' in cmd.get_names_of_type('object:molecule'):
        need(('annotations' in enabled)==(name=='Pocket'),'Wrong legend scene')
        if packet['layout']['selected']['tags']:
            need(('tags' in enabled)==(name=='Pocket'),'Wrong keyed-tag scene')
            if direct_display(packet.get('display_annotations')):need('tag_leaders' not in cmd.get_names('objects'),'Direct labels prohibit leader objects, even hidden')
            else:need(('tag_leaders' in enabled)==(name=='Pocket'),'Wrong keyed-tag scene')
    return state


def annotation_snapshot(cmd,packet,display=None):
    """Bind own native annotation object data, including stored label strings.

    This checks saved data, not glyph readability or actual pixel visibility.
    Unsupported native serialization fails instead of making a label claim.
    """
    score=packet['pose'].get('score')
    expected=['Predicted docking pose '+packet['pose']['id'],'rank '+str(packet['pose']['rank'])+'; score '+('not_assessed' if score is None else str(score))+' '+packet['score_units']]
    expected += [line for row in packet['layout']['legend'] for line in row['lines']]
    result={}
    for name in ['annotations']+(['tags'] if packet['layout']['selected']['tags'] else []):
        rows=cmd.get_session(names=name,partial=1)['names'];row=next(r for r in rows if r and r[0]==name)
        raw=json.dumps(row[5],sort_keys=True,separators=(',',':'),allow_nan=False).encode();strings=[]
        def collect(v):
            if type(v) is str:strings.append(v)
            elif type(v) in (list,tuple):
                for item in v:collect(item)
            elif type(v) is dict:
                for item in v.values():collect(item)
        collect(row[5]);required=expected if name=='annotations' else ([t['text'] for t in display['items']['tags']] if direct_display(display) else [t['tag'] for t in packet['layout']['selected']['tags']])
        need(all(value in strings for value in required),'Annotation label content missing')
        result[name]={'native_object_data_sha256':hashlib.sha256(raw).hexdigest(),'expected_label_strings':required,'label_atoms':cmd.count_atoms(name+' and rep labels')}
    return result


def label_ids(object_name,count):
    """Conservative four-character ASCII names; never native PS/ID heuristics."""
    need(object_name in ('annotations','tags') and type(count) is int and 0<=count<=1000,'Unsupported label object/count; at most1000 declared IDs per object')
    prefix='A' if object_name=='annotations' else 'T'
    return [prefix+('%03d'%i) for i in range(count)]


def declared_label_plan(object_name,plan):
    need(type(plan) is list,'Declared label plan must be a list')
    expected_ids=label_ids(object_name,len(plan))
    need(all(type(item) is dict for item in plan),'Malformed declared label plan')
    ids=[item.get('annotation_id') for item in plan]
    need(ids==expected_ids,'Missing/duplicate/unsupported declared label IDs')
    roles={'residue_tag'} if object_name=='tags' else {'legend','empty_event_heading','event_assessment','caption_pointer','pose_title','rank_score','retained_events','unobserved_model','rmsd_status','layout_status'}
    for item in plan:
        need(type(item.get('text')) is str and type(item.get('role')) is str and item['role'] in roles,'Missing label text/declared role')
        xyz=item.get('xyz')
        try:finite_anchor=type(xyz) in (list,tuple) and len(xyz)==3 and all(type(x) in (int,float) and math.isfinite(x) for x in xyz)
        except OverflowError:finite_anchor=False
        need(finite_anchor,'Declared label anchor must be a finite numeric triple')
        need('source_link' in item,'Missing explicit declared label source linkage')
        source=item.get('source_link')
        if item['role'] in ('legend','residue_tag'):
            need(type(source) is dict and all(k in source for k in ('tag','tag_annotation_id','residue_key','source_residue','source_anchor_xyz','planned_label_xyz')) and type(source['source_residue']) is dict,'Missing declared label source linkage')
            tag_id=source['tag_annotation_id']
            need(type(tag_id) is str and len(tag_id)==4 and tag_id[0]=='T' and all('0'<=c<='9' for c in tag_id[1:]),'Unsupported linked tag ID')
            if object_name=='tags':need(tag_id==item['annotation_id'] and source['tag']==item['text'],'Wrong declared tag role/source linkage')
        else:need(source is None,'Unexpected source linkage for declared label role')
    return dict(zip(ids,plan))


def match_label_plan(object_name,plan,actual,xyz_tolerance):
    """Match PLAN only by explicit names; never sort/mutate native observations."""
    declared=declared_label_plan(object_name,plan)
    need(type(actual) is list and len(actual)<=1000,'Unsupported native label count')
    buckets={};invalid=[]
    for position,atom in enumerate(actual):
        identifier=atom.get('name')
        if type(identifier) is not str:
            invalid.append({'native_position':position,'name_typed':native_typed(identifier)});continue
        buckets.setdefault(identifier,[]).append((position,atom))
    duplicates=[identifier for identifier,rows in buckets.items() if len(rows)!=1]
    missing=[identifier for identifier in declared if identifier not in buckets]
    unexpected=[identifier for identifier in buckets if identifier not in declared]
    ids_match=len(actual)==len(plan) and not (invalid or duplicates or missing or unexpected)
    pairs=[]
    for identifier,item in declared.items():
        rows=buckets.get(identifier,[]);position,atom=rows[0] if len(rows)==1 else (None,None)
        text_match=atom is not None and type(atom.get('text')) is str and atom['text']==item['text']
        xyz=atom.get('anchor_xyz') if atom is not None else None;planned=item.get('xyz')
        anchor_match=type(xyz) is list and len(xyz)==3 and type(planned) in (list,tuple) and len(planned)==3 and all(type(x) in (int,float) and math.isfinite(x) and abs(x-y)<=xyz_tolerance for x,y in zip(xyz,planned))
        pairs.append({'annotation_id':identifier,'role':item['role'],'source_link':item['source_link'],'native_position':position,
                      'expected':item,'actual':atom,'text_match':text_match,'anchor_match':anchor_match})
    return {'authority':'declared name -> exact plan text/anchor/role/source; native ID/index are observed metadata only',
            'invalid_names':invalid,'duplicate_ids':duplicates,'missing_ids':missing,'unexpected_ids':unexpected,'matched_by_declared_id':pairs,
            'checks':{'declared_ids':ids_match,'complete_texts_by_declared_id':ids_match and all(p['text_match'] for p in pairs),
                      'planned_anchors_existing_XYZ_tolerance':ids_match and all(p['anchor_match'] for p in pairs),'declared_role_source_links':ids_match}}


def _base_annotation_items(packet,layout_module):
    """One ordered producer for existing texts/anchors; no display-style changes."""
    view=packet['layout']['selected']['view'];unproject=layout_module['unproject_pixel'];rules=packet['rules'];pose=packet['pose']
    result={'annotations':[],'tags':[],'leader_links':[]};by_key={t['key']:t for t in packet['layout']['selected']['tags']}
    tag_ids=label_ids('tags',len(packet['layout']['selected']['tags']))
    tag_id_by_key={t['key']:identifier for t,identifier in zip(packet['layout']['selected']['tags'],tag_ids)}
    need(len(tag_id_by_key)==len(tag_ids),'Ambiguous source linkage for declared tag IDs')
    def link(tag):
        return {'tag':tag['tag'],'tag_annotation_id':tag_id_by_key[tag['key']],'residue_key':tag['key'],'source_residue':packet['residues'][tag['key']],
                'source_anchor_xyz':tag['xyz'],'planned_label_xyz':tag['label_xyz']}
    def add(text,xyz,role,source=None):result['annotations'].append({'text':text,'xyz':xyz,'role':role,'source_link':source})
    text=['Predicted docking pose '+pose['id'],'rank '+str(pose['rank'])+'; score '+layout_module['number_text'](pose.get('score'))+' '+packet['score_units']]
    text+=['Retained events: '+('not_assessed' if packet['event_count'] is None else str(packet['event_count']))+'; key residues are NOT energy contributions.']
    for row in packet['layout']['legend']:
        for j,line in enumerate(row['lines']):
            add(line,unproject(row['x'],row['y']+j*rules['legend_line_px'],0,view),'legend',link(by_key[row['key']]))
    if not packet['layout']['legend']:
        lines=['No current event-residue list.',
               'Empty recorded array; analysis limits remain.' if packet['events_present'] else 'Unavailable / not_assessed, NOT zero contacts.',
               'See retained status and limits in caption.txt.']
        for i,line in enumerate(lines):add(line,unproject((rules['width']+rules['plot_width'])/2,210+i*26,0,view),('empty_event_heading','event_assessment','caption_pointer')[i])
    for i,line in enumerate(text):add(line,unproject(rules['plot_width']/2,34+i*26,0,view),('pose_title','rank_score','retained_events')[i])
    footer=['Unobserved model atoms: '+str(len(packet['zero_occupancy_serials']))+'; full limits in caption.txt.',
            'RMSD status: '+('not_assessed' if packet.get('rmsd_status') is None else str(packet['rmsd_status']))+'; no new interaction or experimental binding-mode claim.',
            packet['layout']['status']+'; actual pixel inspection still required.']
    for i,line in enumerate(footer):add(line,unproject(rules['width']/2,rules['height']-90+i*24,0,view),('unobserved_model','rmsd_status','layout_status')[i])
    for tag in packet['layout']['selected']['tags']:
        source=link(tag);result['tags'].append({'text':tag['tag'],'xyz':tag['label_xyz'],'role':'residue_tag','source_link':source});result['leader_links'].append(source)
    for object_name in ('annotations','tags'):
        for item,identifier in zip(result[object_name],label_ids(object_name,len(result[object_name]))):item['annotation_id']=identifier
        declared_label_plan(object_name,result[object_name])
    return result


def _annotation_box(x,y,width,height):return [x-width/2,y-height/2,x+width/2,y+height/2]
def _annotation_overlap(a,b):return a[0]<b[2] and a[2]>b[0] and a[1]<b[3] and a[3]>b[1]
def _annotation_center_x(x,width,frame_width,edge):
    if width>frame_width-2*edge:return x
    half=width/2;low=edge+half;high=frame_width-edge-half
    x=min(max(x,low),high)
    # Keep the exact existing box guard even at a floating-point boundary.
    if x-half<edge:x=min(high,math.nextafter(x,math.inf))
    if x+half>frame_width-edge:x=max(low,math.nextafter(x,-math.inf))
    return x
def _display_exact(a,b):return json.dumps(a,sort_keys=True,separators=(',',':'),allow_nan=False)==json.dumps(b,sort_keys=True,separators=(',',':'),allow_nan=False)


def _display_text_plan(packet,layout_module,s,version):
    """Shared exact header/legend/footer placement; no tag placement or scoring."""
    items=copy.deepcopy(_base_annotation_items(packet,layout_module));r=packet['rules']
    view=packet['layout']['selected']['view'];project=layout_module['project'];unproject=layout_module['unproject_pixel']
    result={'version':version,'preset':copy.deepcopy(s),'status':'READY','reasons':[],
            'items':items,'tags_by_id':{},'leaders':[],'annotation_boxes':[],
            'declared_ids':{name:[x['annotation_id'] for x in items[name]] for name in ('annotations','tags')},
            'claim':'Deterministic display proxies, not actual glyph visibility or chemical interactions'}
    def stop(reason):
        result['status']='NEEDS_REVIEW';result['reasons'].append(reason);return result
    atoms=packet['atoms']+packet['pose']['atoms']
    if len(atoms)>s['max_obstacle_atoms'] or len(items['tags'])>s['max_tags']:
        result['items']=None;return stop('annotation_resource_capacity; no labels discarded')
    w,h=r['width'],r['height'];edge=s['edge_px'];front_distance=view[15]+s['front_plane_inset_A']
    world_per_pixel=2*abs(view[11])*math.tan(math.radians(view[17]/2))/h
    radius=s['leader_radius_px']*world_per_pixel
    projected_all=[project(a['xyz'],view) for a in atoms]
    if not projected_all or not (view[15]+radius<front_distance<view[16]-radius) or any(p[3]<=front_distance+radius for p in projected_all):
        result['items']=None;return stop('No safe annotation front plane inside unchanged camera clipping range')
    depth=-view[11]-front_distance;result['front_depth']=depth;result['leader_radius_A']=radius
    legend_left=r['plot_width']+s['legend_left_from_plot_px'];legend_right=w-s['legend_right_inset_px'];legend_x=(legend_left+legend_right)/2
    legend_y=s['legend_top_px'];previous_key=None
    header={'pose_title':0,'rank_score':1,'retained_events':2};footer={'unobserved_model':0,'rmsd_status':1,'layout_status':2}
    empty={'empty_event_heading':0,'event_assessment':1,'caption_pointer':2}
    for item in items['annotations']:
        role=item['role']
        if role=='legend':
            key=item['source_link']['residue_key']
            if previous_key is not None and key!=previous_key:legend_y+=s['legend_row_gap_px']
            x,y=legend_x,legend_y;legend_y+=s['legend_line_px'];previous_key=key
        elif role in header:x,y=w/2,s['header_y_px'][header[role]]
        elif role in footer:x,y=w/2,h-s['footer_bottom_offsets_px'][footer[role]]
        else:x,y=legend_x,s['legend_top_px']+empty[role]*s['legend_line_px']
        text_width=max(1,len(item['text']))*s['text_px']*s['glyph_width_em_proxy']
        if role!='legend':x=_annotation_center_x(x,text_width,w,edge)
        box=_annotation_box(x,y,text_width,s['text_px']*s['text_height_em_proxy'])
        if box[0]<edge or box[1]<edge or box[2]>w-edge or box[3]>h-edge:
            stop('annotation_text_outside_frame: '+item['annotation_id'])
        if role=='legend' and (box[0]<legend_left or box[2]>legend_right):stop('legend_width_capacity: '+item['annotation_id'])
        if any(_annotation_overlap(box,b['box']) for b in result['annotation_boxes']):stop('annotation_text_overlap: '+item['annotation_id'])
        item['xyz']=unproject(x,y,depth,view);item['display_pixel']=[x,y]
        result['annotation_boxes'].append({'annotation_id':item['annotation_id'],'box':box})
    return result


def pocket_display_plan(packet,layout_module):
    """Legacy distant callouts; unchanged post-camera placement and leaders."""
    s=ANNOTATION_PRESET;r=packet['rules'];result=_display_text_plan(packet,layout_module,s,'pocket-display-plan-1')
    if result['items'] is None:return result
    items=result['items'];view=packet['layout']['selected']['view'];project=layout_module['project'];unproject=layout_module['unproject_pixel']
    w,h=r['width'],r['height'];edge=s['edge_px'];depth=result['front_depth']
    def stop(reason):
        result['status']='NEEDS_REVIEW';result['reasons'].append(reason);return result
    keys=set(packet['key_serials']);obstacles=[a for a in packet['atoms'] if a['serial'] in keys]+packet['pose']['atoms']
    projected=[project(a['xyz'],view) for a in obstacles];pad=s['molecular_extent_padding_px']
    extent=[min(p[0] for p in projected)-pad,min(p[1] for p in projected)-pad,max(p[0] for p in projected)+pad,max(p[1] for p in projected)+pad]
    result['crowded_stick_extent_px']=extent
    tw,th=s['tag_box_px'];x0=r['margin_px']+tw/2;x1=r['plot_width']-s['callout_right_inset_from_plot_px']-tw/2
    y0=s['callout_top_px']+th/2;y1=h-s['callout_bottom_inset_px']-th/2;dx,dy=s['grid_step_px']
    nx=max(0,math.floor((x1-x0)/dx)+1);ny=max(0,math.floor((y1-y0)/dy)+1)
    if nx*ny>s['max_grid_candidates']:
        result['items']=None;return stop('annotation_grid_resource_capacity')
    grid=[(x0+i*dx,y0+j*dy) for j in range(ny) for i in range(nx)];result['grid_candidates']=len(grid)
    placed=[];comparisons=0;camera_tags={t['key']:t for t in packet['layout']['selected']['tags']}
    for item in items['tags']:
        identifier=item['annotation_id'];link=item['source_link'];scored=camera_tags[link['residue_key']]
        source=project(link['source_anchor_xyz'],view);choices=[]
        for x,y in grid:
            comparisons+=1+len(result['annotation_boxes'])+len(placed)
            if comparisons>s['max_plan_comparisons']:
                result['items']=None;return stop('annotation_placement_resource_capacity')
            box=_annotation_box(x,y,tw,th)
            separated=[box[0]-s['tag_gap_px']/2,box[1]-s['tag_gap_px']/2,box[2]+s['tag_gap_px']/2,box[3]+s['tag_gap_px']/2]
            if _annotation_overlap(box,extent) or any(_annotation_overlap(box,a['box']) for a in result['annotation_boxes']) or any(_annotation_overlap(separated,b) for b in placed):continue
            choices.append((((x-source[0])**2+(y-source[1])**2,y,x),x,y,box,separated))
        endpoint=None;pixel=None
        if choices:
            _,x,y,box,separated=min(choices,key=lambda c:c[0]);placed.append(separated);pixel=[x,y];endpoint=unproject(x,y,depth,view)
        else:stop('No separated callout capacity: '+identifier)
        if not (edge<=source[0]<=w-edge and edge<=source[1]<=h-edge):stop('Source anchor outside frame: '+identifier)
        link['camera_scoring_label_xyz']=copy.deepcopy(scored['label_xyz']);link['planned_label_xyz']=endpoint
        item['xyz']=endpoint;item['display_pixel']=pixel
        result['tags_by_id'][identifier]={'annotation_id':identifier,'tag':link['tag'],'residue_key':link['residue_key'],
            'source_residue':copy.deepcopy(link['source_residue']),'source_anchor_xyz':copy.deepcopy(link['source_anchor_xyz']),
            'camera_scoring_label_xyz':copy.deepcopy(scored['label_xyz']),'display_xyz':endpoint,'display_pixel':pixel}
        if endpoint is not None:
            result['leaders'].append({'annotation_id':identifier,'vertices':[copy.deepcopy(link['source_anchor_xyz']),unproject(source[0],source[1],depth,view),endpoint]})
    for item in items['annotations']:
        if item['source_link'] is not None:
            link=item['source_link'];target=result['tags_by_id'][link['tag_annotation_id']]
            link['camera_scoring_label_xyz']=copy.deepcopy(target['camera_scoring_label_xyz']);link['planned_label_xyz']=target['display_xyz']
    items['leader_links']=[item['source_link'] for item in items['tags']]
    result['placement_comparisons']=comparisons
    if result['status']=='READY':
        for name in ('annotations','tags'):declared_label_plan(name,items[name])
    return result


def direct_residue_texts(packet):
    """Source identity, never native label order, text uniqueness or inferred state."""
    rows={};groups={}
    def field(value):
        need(type(value) is str,'Direct residue identity requires literal string fields')
        return value if value and all(c.isascii() and (c.isalnum() or c in '_-') for c in value) else json.dumps(value,ensure_ascii=True)
    for key in packet['key_residue_keys']:
        r=packet['residues'][key]
        need(all(type(r[k]) is str for k in ('chain','resname','insertion')),'Direct residue identity requires literal string fields')
        need(type(r['number']) is int and type(r['source_TER_segment']) is int and (r['source_model'] is None or type(r['source_model']) is int),'Direct residue identity has unsupported number/model/segment')
        chain=field(r['chain']) if r['chain'] else '<blank>'
        name=field(r['resname']);insertion=field(r['insertion']) if r['insertion'] else ''
        text=chain+':'+name+str(r['number'])+insertion
        rows[key]=text;groups.setdefault(text,[]).append(key)
    for text,keys in groups.items():
        if len(keys)>1:
            identities=set()
            for key in keys:
                r=packet['residues'][key];identity=(r['source_model'],r['source_TER_segment'])
                need(identity not in identities,'Ambiguous complete source residue identity; no invented label suffix')
                identities.add(identity)
                rows[key]=text+' [model='+('<none>' if identity[0] is None else str(identity[0]))+';seg='+str(identity[1])+']'
    need(len(set(rows.values()))==len(rows),'Ambiguous formatted source residue identity')
    return rows


def _point_box_distance(point,box):
    return math.hypot(max(box[0]-point[0],0,point[0]-box[2]),max(box[1]-point[1],0,point[1]-box[3]))


def _direct_offsets(width,height,s):
    x=width/2+s['direct_gap_px'];y=height/2+s['direct_gap_px'];j=s['direct_jitter_px']
    return [(sign*x,dy) for sign in (1,-1) for dy in (0,-j,j)]+[(dx,sign*y) for sign in (-1,1) for dx in (0,-j,j)]


def direct_residue_plan(packet,layout_module):
    """Small bounded local choices; source/camera/candidate/chemistry stay immutable."""
    s=DIRECT_RESIDUE_PRESET;result=_display_text_plan(packet,layout_module,s,'direct-residue-plan-1')
    # No leader metadata/geometry even in an incomplete direct plan.
    if result['items'] is None:return result
    items=result['items'];items['leader_links']=[]
    def stop(reason):
        result['status']='NEEDS_REVIEW';result['reasons'].append(reason)
    try:texts=direct_residue_texts(packet)
    except ValueError as exc:
        stop(str(exc));return result
    view=packet['layout']['selected']['view'];project=layout_module['project'];unproject=layout_module['unproject_pixel']
    r=packet['rules'];edge=s['edge_px'];pad=s['direct_stick_padding_px'];groups={};atom_by_serial={a['serial']:a for a in packet['atoms']}
    for key in packet['key_residue_keys']:
        residue=packet['residues'][key];serials=residue['serials']
        need(serials and len(set(serials))==len(serials) and all(n in atom_by_serial for n in serials),'Missing direct-label source residue atoms')
        groups[key]=[project(atom_by_serial[n]['xyz'],view) for n in serials]
    obstacle_boxes=[]
    def obstacle(points):
        obstacle_boxes.append([min(p[0] for p in points)-pad,min(p[1] for p in points)-pad,max(p[0] for p in points)+pad,max(p[1] for p in points)+pad])
    visible={n for key in packet['key_residue_keys'] for n in packet['residues'][key]['serials']}
    projected={n:project(atom_by_serial[n]['xyz'],view) for n in visible}
    ligand=[project(a['xyz'],view) for a in packet['pose']['atoms']]
    for point in [*projected.values(),*ligand]:obstacle([point])
    edges=packet['receptor_edges'];ligand_edges=packet['ligand_mol_edges']
    if len(edges)+len(ligand_edges)>s['max_plan_comparisons']:
        stop('direct_edge_resource_capacity; no labels discarded');return result
    for e in edges:
        if e['a'] in visible and e['b'] in visible:obstacle([projected[e['a']],projected[e['b']]])
    for e in ligand_edges:obstacle([ligand[e['a']],ligand[e['b']]])
    placed=[];comparisons=0;scored={t['key']:t for t in packet['layout']['selected']['tags']}
    result['local_candidates_per_tag']=s['direct_max_candidates']
    for item in items['tags']:
        identifier=item['annotation_id'];link=item['source_link'];key=link['residue_key'];old=scored[key]
        item['text']=texts[key];link['legacy_tag']=link['tag'];link['tag']=texts[key]
        width=len(item['text'])*s['tag_px']*s['glyph_width_em_proxy']+s['direct_box_padding_px']
        height=s['tag_px']*s['text_height_em_proxy']+s['direct_box_padding_px'];source=project(link['source_anchor_xyz'],view)
        candidates=[]
        for index,(dx,dy) in enumerate(_direct_offsets(width,height,s)):
            comparisons+=len(obstacle_boxes)+len(result['annotation_boxes'])+len(placed)+sum(map(len,groups.values()))
            if comparisons>s['max_plan_comparisons']:
                stop('direct_placement_resource_capacity; no labels discarded');break
            x,y=source[0]+dx,source[1]+dy;box=_annotation_box(x,y,width,height)
            if math.hypot(dx,dy)>s['direct_max_center_px'] or box[0]<edge or box[1]<edge or box[2]>r['width']-edge or box[3]>r['height']-edge:continue
            separated=[box[0]-s['tag_gap_px']/2,box[1]-s['tag_gap_px']/2,box[2]+s['tag_gap_px']/2,box[3]+s['tag_gap_px']/2]
            if any(_annotation_overlap(box,b) for b in obstacle_boxes) or any(_annotation_overlap(box,b['box']) for b in result['annotation_boxes']) or any(_annotation_overlap(separated,b) for b in placed):continue
            own=min(_point_box_distance(p,box) for p in groups[key])
            if own>s['direct_max_source_gap_px']:continue
            others=[_point_box_distance(p,box) for k,points in groups.items() if k!=key for p in points]
            if others and min(others)<own+s['direct_ambiguity_margin_px']:continue
            candidates.append(((dx*dx+dy*dy,index),x,y,box,separated,own))
        endpoint=None;pixel=None
        if candidates and comparisons<=s['max_plan_comparisons']:
            _,x,y,box,separated,own=min(candidates,key=lambda c:c[0]);placed.append(separated);pixel=[x,y]
            endpoint=unproject(x,y,result['front_depth'],view)
            result['annotation_boxes'].append({'annotation_id':identifier,'box':box,'source_gap_px':own})
        else:stop('No readable unambiguous local label capacity: '+identifier+' '+texts[key])
        link['camera_scoring_label_xyz']=copy.deepcopy(old['label_xyz']);link['planned_label_xyz']=endpoint
        item['xyz']=endpoint;item['display_pixel']=pixel
        result['tags_by_id'][identifier]={'annotation_id':identifier,'tag':texts[key],'legacy_tag':old['tag'],'residue_key':key,
            'source_residue':copy.deepcopy(link['source_residue']),'source_anchor_xyz':copy.deepcopy(link['source_anchor_xyz']),
            'camera_scoring_label_xyz':copy.deepcopy(old['label_xyz']),'display_xyz':endpoint,'display_pixel':pixel}
    for item in items['annotations']:
        if item['source_link'] is not None:
            link=item['source_link'];target=result['tags_by_id'][link['tag_annotation_id']]
            link['camera_scoring_label_xyz']=copy.deepcopy(target['camera_scoring_label_xyz']);link['planned_label_xyz']=target['display_xyz']
    result['placement_comparisons']=comparisons
    if result['status']=='READY':
        for name in ('annotations','tags'):declared_label_plan(name,items[name])
    return result


class _FootprintLimit(ValueError):
    pass


class _FootprintWork:
    """Conservative work units charged BEFORE each bounded operation/query."""
    def __init__(self,limit):
        need(type(limit) is int and limit>=0,'Invalid footprint work bound')
        self.limit=limit;self.used=0;self.categories={};self.denied=None

    def take(self,kind,count=1):
        need(type(count) is int and count>=0,'Invalid footprint work charge')
        if self.used+count>self.limit:
            self.denied={'category':kind,'requested':count,'used':self.used,'limit':self.limit}
            raise _FootprintLimit('direct_footprint_work_limit: '+kind)
        self.used+=count;self.categories[kind]=self.categories.get(kind,0)+count

    def receipt(self):
        return {'limit':self.limit,'used':self.used,'categories':self.categories,'denied':self.denied}


def _footprint_candidates(points,width,height,source,preset,work,audit):
    """Four own-footprint edges, three tangents each; never a case-specific grid."""
    need(points,'Missing own footprint points')
    work.take('footprint_extrema',4*len(points))
    lowx=min(p[0] for p in points);highx=max(p[0] for p in points)
    lowy=min(p[1] for p in points);highy=max(p[1] for p in points)
    audit['footprint']=[lowx,lowy,highx,highy];gap=preset['direct_gap_px']
    need(preset['direct_max_candidates']==12,'Unsupported footprint proposal contract')
    work.take('candidate_generation_and_dedup',24)
    cx=min(max(source[0],lowx),highx);cy=min(max(source[1],lowy),highy)
    edges=[('top',[(x,lowy-height/2-gap) for x in (cx,lowx,highx)]),
           ('bottom',[(x,highy+height/2+gap) for x in (cx,lowx,highx)]),
           ('left',[(lowx-width/2-gap,y) for y in (cy,lowy,highy)]),
           ('right',[(highx+width/2+gap,y) for y in (cy,lowy,highy)])]
    seen=set();rows=[];proposals=0
    for side,centers in edges:
        for tangent,center in enumerate(centers):
            proposals+=1
            need(proposals<=preset['direct_max_candidates'],'Footprint candidate generation exceeds frozen bound')
            if center in seen:continue
            seen.add(center);x,y=center
            rows.append({'candidate_id':audit['annotation_id']+'-C%02d'%(proposals-1),'edge':side,'tangent':tangent,
                'proposal_index':proposals-1,'center':[x,y],'box':_annotation_box(x,y,width,height),
                'distance_squared_px':(x-source[0])**2+(y-source[1])**2,'status':'NOT_EVALUATED','reason':'not_yet_evaluated'})
    audit.update(raw_proposals=proposals,unique_candidates=len(rows),candidates=rows,order_complete=False)
    work.take('candidate_order_upper_bound',len(rows)*len(rows))
    rows.sort(key=lambda c:(c['distance_squared_px'],c['proposal_index']))
    audit['order_complete']=True
    return rows


def _footprint_rejection(candidate,source,key,groups,obstacles,glyphs,placed,rules,preset,work):
    """Same v1 numerical guards, with first rejection witness and charged queries."""
    box=candidate['box'];edge=preset['edge_px']
    work.take('center_query')
    distance=math.hypot(candidate['center'][0]-source[0],candidate['center'][1]-source[1])
    if distance>preset['direct_max_center_px']:return ('center_limit',{'distance_px':distance,'limit_px':preset['direct_max_center_px']})
    work.take('frame_query')
    if box[0]<edge or box[1]<edge or box[2]>rules['width']-edge or box[3]>rules['height']-edge:return ('frame',{'box':box,'edge_px':edge})
    for obstacle in obstacles:
        work.take('obstacle_query')
        if _annotation_overlap(box,obstacle['box']):return ('obstacle',obstacle)
    for glyph in glyphs:
        work.take('glyph_query')
        if _annotation_overlap(box,glyph['box']):return ('glyph',glyph)
    separated=[box[0]-preset['tag_gap_px']/2,box[1]-preset['tag_gap_px']/2,box[2]+preset['tag_gap_px']/2,box[3]+preset['tag_gap_px']/2]
    for glyph in placed:
        work.take('placed_label_query')
        if _annotation_overlap(separated,glyph['box']):return ('placed_tag',glyph)
    own=None;neighbor=None
    for other,points in groups.items():
        for point in points:
            work.take('own_gap_query' if other==key else 'neighbor_query')
            d=_point_box_distance(point['pixel'],box);witness={'distance_px':d,'residue_key':other,'serial':point['serial']}
            if other==key:
                if own is None or d<own['distance_px']:own=witness
            elif neighbor is None or d<neighbor['distance_px']:neighbor=witness
    need(own is not None,'Missing own-source footprint distance')
    candidate['own_distance']=own;candidate['neighbor_distance']=neighbor
    if own['distance_px']>preset['direct_max_source_gap_px']:return ('own_gap',own)
    if neighbor is not None and neighbor['distance_px']<own['distance_px']+preset['direct_ambiguity_margin_px']:return ('neighbor_ambiguity',{'own':own,'neighbor':neighbor,'margin_px':preset['direct_ambiguity_margin_px']})
    return None


def footprint_residue_plan(packet,layout_module):
    """Explicit v2 only; v1 finite-offset planner and its assertions stay intact."""
    s=DIRECT_FOOTPRINT_PRESET;items=copy.deepcopy(_base_annotation_items(packet,layout_module));items['leader_links']=[]
    result={'version':'direct-residue-footprint-plan-2','preset':copy.deepcopy(s),'status':'READY','reasons':[],
        'items':items,'tags_by_id':{},'leaders':[],'annotation_boxes':[],
        'declared_ids':{name:[i['annotation_id'] for i in items[name]] for name in ('annotations','tags')},
        'claim':'Footprint-based display proxies only; neither global feasibility nor pixel/readability proof',
        'placement_audit':{'method':s['candidate_method'],'required_ids':[i['annotation_id'] for i in items['tags']],'tags':{}},
        'local_candidates_per_tag':s['direct_max_candidates']}
    work=_FootprintWork(s['max_plan_comparisons']);audit=result['placement_audit']
    def stop(reason):
        result['status']='NEEDS_REVIEW';result['reasons'].append(reason)
    try:texts=direct_residue_texts(packet)
    except ValueError as exc:
        stop(str(exc));result['work']=work.receipt();return result
    # Retain ALL exact identities/links before any capacity or work refusal.
    for item in items['tags']:
        link=item['source_link'];identifier=item['annotation_id'];key=link['residue_key']
        link['legacy_tag']=link['tag'];link['tag']=texts[key]
        link['camera_scoring_label_xyz']=copy.deepcopy(link['planned_label_xyz']);link['planned_label_xyz']=None
        item.update(text=texts[key],xyz=None,display_pixel=None)
        target={'annotation_id':identifier,'tag':texts[key],'legacy_tag':link['legacy_tag'],'residue_key':key,
            'source_residue':copy.deepcopy(link['source_residue']),'source_anchor_xyz':copy.deepcopy(link['source_anchor_xyz']),
            'camera_scoring_label_xyz':copy.deepcopy(link['camera_scoring_label_xyz']),'display_xyz':None,'display_pixel':None}
        result['tags_by_id'][identifier]=target
        audit['tags'][identifier]={'annotation_id':identifier,'required_identity':copy.deepcopy(target),'status':'NOT_EVALUATED',
            'reason':'not_yet_generated','raw_proposals':0,'unique_candidates':0,'evaluated':0,'candidates':[],'selected_candidate':None}
    try:
        atoms=packet['atoms']+packet['pose']['atoms'];n=len(items['annotations'])
        if len(atoms)>s['max_obstacle_atoms'] or len(items['tags'])>s['max_tags']:raise _FootprintLimit('direct_footprint_resource_capacity; no labels discarded')
        work.take('shared_text_front_plane_upper_bound',len(atoms)+n*(n-1)//2+3*n+2*len(items['tags']))
        common=_display_text_plan(packet,layout_module,s,result['version'])
        if common['items'] is None:raise _FootprintLimit(';'.join(common['reasons']))
        items['annotations']=common['items']['annotations'];result['annotation_boxes']=common['annotation_boxes']
        result['front_depth']=common['front_depth'];result['leader_radius_A']=common['leader_radius_A']
        if common['status']!='READY':raise _FootprintLimit(';'.join(common['reasons']))
        view=packet['layout']['selected']['view'];project=layout_module['project'];unproject=layout_module['unproject_pixel']
        work.take('source_index_scan',len(packet['atoms']))
        by_serial={a['serial']:a for a in packet['atoms']};groups={};projected={};owners={}
        for key in packet['key_residue_keys']:
            serials=packet['residues'][key]['serials'];work.take('source_membership_scan',len(serials))
            need(serials and len(set(serials))==len(serials) and all(n in by_serial for n in serials),'Missing footprint source residue atoms')
            groups[key]=[]
            for serial in serials:
                work.take('source_projection');need(serial not in owners,'Ambiguous footprint atom/residue ownership')
                pixel=project(by_serial[serial]['xyz'],view);owners[serial]=key;projected[serial]=pixel
                groups[key].append({'serial':serial,'pixel':pixel})
        obstacles=[];pad=s['direct_stick_padding_px']
        def obstacle(points,kind,identity):
            work.take('obstacle_construction')
            box=[min(p[0] for p in points)-pad,min(p[1] for p in points)-pad,max(p[0] for p in points)+pad,max(p[1] for p in points)+pad]
            obstacles.append({'kind':kind,'identity':identity,'box':box})
        for serial,pixel in projected.items():obstacle([pixel],'residue_atom',{'serial':serial,'residue_key':owners[serial]})
        ligand=[]
        for index,atom in enumerate(packet['pose']['atoms']):
            work.take('ligand_projection');pixel=project(atom['xyz'],view);ligand.append(pixel);obstacle([pixel],'ligand_atom',{'index':index})
        for bond in packet['receptor_edges']:
            work.take('receptor_edge_scan')
            if bond['a'] in projected and bond['b'] in projected:obstacle([projected[bond['a']],projected[bond['b']]],'residue_stick',{'a':bond['a'],'b':bond['b']})
        for bond in packet['ligand_mol_edges']:
            work.take('ligand_edge_scan');obstacle([ligand[bond['a']],ligand[bond['b']]],'ligand_stick',{'a':bond['a'],'b':bond['b']})
        placed=[]
        for item in items['tags']:
            identifier=item['annotation_id'];link=item['source_link'];key=link['residue_key'];record=audit['tags'][identifier]
            work.take('anchor_projection');source=project(link['source_anchor_xyz'],view)
            width=len(item['text'])*s['tag_px']*s['glyph_width_em_proxy']+s['direct_box_padding_px'];height=s['tag_px']*s['text_height_em_proxy']+s['direct_box_padding_px']
            candidates=_footprint_candidates([p['pixel'] for p in groups[key]],width,height,source,s,work,record)
            for candidate in candidates:
                work.take('candidate_evaluation');record['evaluated']+=1
                candidate.update(status='EVALUATING',reason=None)
                rejection=_footprint_rejection(candidate,source,key,groups,obstacles,result['annotation_boxes'],placed,packet['rules'],s,work)
                if rejection is not None:
                    candidate.update(status='REJECTED',reason=rejection[0],witness=rejection[1]);continue
                work.take('endpoint_projection');pixel=candidate['center'];endpoint=unproject(*pixel,result['front_depth'],view)
                candidate.update(status='SELECTED',reason='nearest_feasible');record.update(status='PLACED',reason='nearest_feasible',selected_candidate=candidate['candidate_id'])
                item.update(xyz=endpoint,display_pixel=pixel);link['planned_label_xyz']=endpoint
                result['tags_by_id'][identifier].update(display_xyz=endpoint,display_pixel=pixel)
                box=candidate['box'];gap=s['tag_gap_px']/2
                placed.append({'annotation_id':identifier,'box':[box[0]-gap,box[1]-gap,box[2]+gap,box[3]+gap]})
                for other in candidates:
                    if other['status']=='NOT_EVALUATED':other['reason']='nearest_feasible_already_selected'
                break
            if record['status']!='PLACED':
                record.update(status='REFUSED',reason='finite_footprint_candidate_set_exhausted')
                stop('No readable unambiguous footprint capacity: '+identifier+' '+item['text'])
    except _FootprintLimit as exc:
        stop(str(exc))
        for record in audit['tags'].values():
            if record['status']=='NOT_EVALUATED':record.update(status='BLOCKED',reason='work_or_common_capacity_refusal',blocking_detail=str(exc))
            for candidate in record['candidates']:
                if candidate['status']=='EVALUATING':candidate.update(status='BLOCKED',reason='work_limit_during_evaluation',blocking_detail=str(exc))
                elif candidate['status']=='NOT_EVALUATED':candidate.update(reason='work_or_common_capacity_refusal',blocking_detail=str(exc))
    for item in items['annotations']:
        link=item['source_link']
        if link is not None:
            target=result['tags_by_id'][link['tag_annotation_id']]
            link['camera_scoring_label_xyz']=copy.deepcopy(target['camera_scoring_label_xyz']);link['planned_label_xyz']=target['display_xyz']
    result['work']=work.receipt();result['placement_comparisons']=work.used
    if result['status']=='READY':
        for name in ('annotations','tags'):declared_label_plan(name,items[name])
    return result


def verify_footprint_audit(display):
    """Private producer evidence must agree with the SAME source-bound targets."""
    audit=display['placement_audit'];work=display['work'];s=DIRECT_FOOTPRINT_PRESET
    need(audit['method']==s['candidate_method'] and audit['required_ids']==display['declared_ids']['tags'] and set(audit['tags'])==set(display['tags_by_id']),'Incomplete footprint identity audit')
    need(type(work['used']) is int and 0<=work['used']<=work['limit']==s['max_plan_comparisons'] and work['denied'] is None,'Footprint work bound not established')
    need(all(type(n) is int and n>=0 for n in work['categories'].values()) and sum(work['categories'].values())==work['used'],'Footprint work accounting differs')
    for identifier,target in display['tags_by_id'].items():
        record=audit['tags'][identifier];candidates=record['candidates']
        need(record['annotation_id']==identifier and record['status']=='PLACED' and record['raw_proposals']==12 and record['unique_candidates']==len(candidates)<=12 and record['order_complete'] is True and type(record['evaluated']) is int and 1<=record['evaluated']<=len(candidates),'Incomplete/unbounded footprint candidate audit')
        need(all(_display_exact(record['required_identity'][k],target[k]) for k in ('annotation_id','tag','legacy_tag','residue_key','source_residue','source_anchor_xyz','camera_scoring_label_xyz')),'Crossed footprint required identity')
        selected=[(i,c) for i,c in enumerate(candidates) if c['status']=='SELECTED']
        need(len(selected)==1,'Exactly one footprint candidate required')
        index,candidate=selected[0]
        need(record['evaluated']==index+1 and record['selected_candidate']==candidate['candidate_id'] and _display_exact(candidate['center'],target['display_pixel']),'Stale footprint selected endpoint')
        need(all(c['status']=='REJECTED' and type(c.get('witness')) is dict for c in candidates[:index]) and all(c['status']=='NOT_EVALUATED' and c['reason']=='nearest_feasible_already_selected' for c in candidates[index+1:]),'Untruthful footprint candidate disposition')


def verify_direct_plan(packet,layout_module,display):
    """Bind declared IDs/text/source/display endpoints; native rows stay lossless."""
    preset=DIRECT_FOOTPRINT_PRESET if footprint_display(display) else DIRECT_RESIDUE_PRESET
    need(display['status']=='READY' and _display_exact(display['preset'],preset),'Unbound/stale direct-residue preset')
    base=_base_annotation_items(packet,layout_module);items=display['items'];targets=display['tags_by_id'];texts=direct_residue_texts(packet)
    need(not display['leaders'] and items['leader_links']==[],'Direct labels prohibit all leader geometry/link objects')
    need(set(targets)==set(label_ids('tags',len(base['tags']))),'Incomplete direct source ID inventory')
    for name in ('annotations','tags'):
        declared_label_plan(name,items[name]);need(len(items[name])==len(base[name]),'Incomplete direct annotation content')
        for item,original in zip(items[name],base[name]):
            need(item['annotation_id']==original['annotation_id'] and item['role']==original['role'],'Crossed direct annotation identity/role')
            source=original['source_link'];link=item['source_link']
            expected_text=texts[source['residue_key']] if name=='tags' else original['text']
            need(item['text']==expected_text,'Direct source label text changed')
            if source is None:need(link is None,'Spurious direct annotation source')
            else:
                target=targets[source['tag_annotation_id']]
                need(all(_display_exact(link[k],source[k]) for k in ('tag_annotation_id','residue_key','source_residue','source_anchor_xyz')),'Crossed direct source identity')
                need(_display_exact(link['camera_scoring_label_xyz'],source['planned_label_xyz']) and _display_exact(link['planned_label_xyz'],target['display_xyz']),'Stale direct source/scored/display endpoint')
                if name=='tags':
                    need(link['tag']==expected_text and link['legacy_tag']==source['tag'],'Direct/legacy source ID linkage changed')
                    need(_display_exact(item['xyz'],target['display_xyz']) and item['annotation_id']==target['annotation_id'],'Stale direct native endpoint')
                    need(all(_display_exact(target[k],link[k]) for k in ('tag','legacy_tag','residue_key','source_residue','source_anchor_xyz','camera_scoring_label_xyz')),'Crossed direct display target')
                else:need(link['tag']==source['tag'],'Legacy full identity legend changed')
    if footprint_display(display):verify_footprint_audit(display)


def annotation_items(packet,layout_module):
    plan=pocket_display_plan(packet,layout_module)
    need(plan['status']=='READY','Complete Pocket display plan unavailable: '+','.join(plan['reasons']))
    return plan['items']


def verify_display_plan(packet,layout_module,display):
    """Validate the bound intended recipe without recomputing float endpoints."""
    if direct_display(display):return verify_direct_plan(packet,layout_module,display)
    need(display['version']=='pocket-display-plan-1' and display['status']=='READY' and _display_exact(display['preset'],ANNOTATION_PRESET),'Unbound/stale Pocket display preset')
    base=_base_annotation_items(packet,layout_module);items=display['items'];targets=display['tags_by_id']
    need(set(targets)==set(label_ids('tags',len(base['tags']))),'Unbound/stale display tag IDs')
    for name in ('annotations','tags'):
        declared_label_plan(name,items[name]);need(len(items[name])==len(base[name]),'Incomplete Pocket annotation content')
        for item,original in zip(items[name],base[name]):
            need(all(_display_exact(item[k],original[k]) for k in ('annotation_id','text','role')),'Pocket annotation identity/text/role changed')
            if original['source_link'] is None:need(item['source_link'] is None,'Spurious annotation source linkage')
            else:
                link=item['source_link'];source=original['source_link'];target=targets[link['tag_annotation_id']]
                need(all(_display_exact(link[k],source[k]) for k in ('tag','tag_annotation_id','residue_key','source_residue','source_anchor_xyz')),'Crossed Pocket source identity')
                need(_display_exact(link['camera_scoring_label_xyz'],source['planned_label_xyz']) and _display_exact(link['planned_label_xyz'],target['display_xyz']),'Unbound/stale display endpoint or scored coordinate')
                if name=='tags':
                    need(item['annotation_id']==target['annotation_id'] and _display_exact(item['xyz'],target['display_xyz']),'Unbound/stale tag endpoint')
                    need(all(_display_exact(target[k],link[k]) for k in ('tag','residue_key','source_residue','source_anchor_xyz','camera_scoring_label_xyz')),'Crossed display target source')
    need(_display_exact(items['leader_links'],[item['source_link'] for item in items['tags']]),'Incomplete leader source linkage')
    need([x['annotation_id'] for x in display['leaders']]==label_ids('tags',len(base['tags'])),'Incomplete leader ID inventory')
    for leader in display['leaders']:
        target=targets[leader['annotation_id']];vertices=leader['vertices']
        need(len(vertices)==3 and _display_exact(vertices[0],target['source_anchor_xyz']) and _display_exact(vertices[-1],target['display_xyz']),'Unbound/stale leader source or endpoint')


def create_label_atoms(cmd,object_name,plan):
    """Validate the entire ID table before creating any annotation in this object."""
    declared_label_plan(object_name,plan)
    for item in plan:cmd.pseudoatom(object_name,name=item['annotation_id'],pos=item['xyz'],label=item['text'])


def apply_annotation_style(cmd,preset=None):
    s=ANNOTATION_PRESET if preset is None else preset
    for name in ('annotations','tags'):
        if name in cmd.get_names_of_type('object:molecule'):
            size=s['tag_px'] if name=='tags' else s['text_px']
            cmd.hide('everything',name);cmd.show('labels',name)
            for setting,value in (('label_color',s['text_color']),('label_outline_color',s['outline_color']),('label_size',size),('label_shadow_mode',s['label_shadow_mode']),('label_position',s['label_position'])):cmd.set(setting,value,name)
            actual_size=cmd.get_setting_float('label_size',name);actual_shadow=cmd.get_setting_float('label_shadow_mode',name)
            need(_finite_camera_scalar(actual_size) and actual_size==size and _finite_camera_scalar(actual_shadow) and actual_shadow==s['label_shadow_mode'],'Native annotation style setting not applied: '+name)
    cmd.set('float_labels',1)


def leader_cgo(display,cylinder,alpha):
    result=[alpha,1.];rgb=display['preset']['leader_rgb'];radius=display['leader_radius_A']
    for leader in display['leaders']:
        vertices=leader['vertices']
        for a,b in zip(vertices,vertices[1:]):result += [cylinder,*a,*b,radius,*rgb,*rgb]
    return result


def annotate(cmd,packet,layout_module,display):
    verify_display_plan(packet,layout_module,display)
    items=display['items']
    create_label_atoms(cmd,'annotations',items['annotations'])
    if direct_display(display):
        need('tag_leaders' not in cmd.get_names('objects'),'Direct labels prohibit existing leader objects')
        create_label_atoms(cmd,'tags',items['tags'])
        apply_annotation_style(cmd,display['preset'])
        return
    # Virtual label anchors and leader CGO are annotations only, never ligand/
    # receptor atoms, chemical bonds, measured contacts or exported chemistry.
    from pymol.cgo import CYLINDER,ALPHA
    need(len(items['tags'])==len(packet['layout']['selected']['tags']),'Incomplete declared tag ID plan')
    create_label_atoms(cmd,'tags',items['tags'])
    if display['leaders']:cmd.load_cgo(leader_cgo(display,CYLINDER,ALPHA),'tag_leaders')
    apply_annotation_style(cmd)


def native_typed(value):
    """Lossless bounded native-row encoding, including tuple/order/float signs."""
    nodes=0
    def visit(v,depth):
        nonlocal nodes
        nodes+=1;need(nodes<=200000 and depth<=64,'Native label row exceeds diagnostic node/depth bound')
        t=type(v);name=t.__name__
        if t is float:
            need(math.isfinite(v),'Nonfinite native label data');return [name,v.hex()]
        if t in (str,int,bool) or v is None:
            need(t is not str or len(v)<=1048576,'Native label text exceeds diagnostic bound');return [name,v]
        if t in (list,tuple):return [name,[visit(x,depth+1) for x in v]]
        if t is dict:return [name,[[visit(k,depth+1),visit(x,depth+1)] for k,x in v.items()]]
        raise TypeError('Unsupported native label type: '+name)
    return visit(value,0)


def label_deltas(expected,actual,limit=64):
    """Typed comparison with original field paths; never drops differing fields."""
    rows=[];truncated=False
    def preview(v):
        raw=json.dumps(v,ensure_ascii=True,separators=(',',':'));return raw if len(raw)<=512 else raw[:512]+' [preview truncated; full snapshot retained]'
    def add(path,reason,a,b):
        nonlocal truncated
        if len(rows)>=limit:truncated=True;return
        rows.append({'path':path,'reason':reason,'expected':preview(a),'actual':preview(b)})
    def walk(a,b,path):
        nonlocal truncated
        if a==b:return
        if len(rows)>=limit:truncated=True;return
        if a[0]!=b[0]:add(path,'type',a,b);return
        kind=a[0]
        if kind in ('list','tuple'):
            if len(a[1])!=len(b[1]):add(path,'length',len(a[1]),len(b[1]))
            for i,(x,y) in enumerate(zip(a[1],b[1])):walk(x,y,path+'['+str(i)+']')
        elif kind=='dict':
            if len(a[1])!=len(b[1]):add(path,'length',len(a[1]),len(b[1]))
            for i,((ka,va),(kb,vb)) in enumerate(zip(a[1],b[1])):
                walk(ka,kb,path+'.keys['+str(i)+']')
                label=ka[1] if ka[0]=='str' else str(i)
                walk(va,vb,path+'['+json.dumps(label,ensure_ascii=True)+']')
        else:
            previous=len(rows);add(path,'value',a,b)
            if kind=='float' and len(rows)>previous:
                x,y=float.fromhex(a[1]),float.fromhex(b[1]);rows[-1].update(expected_numeric=x,actual_numeric=y,signed_delta=y-x)
    walk(expected,actual,'$')
    return {'equal':expected==actual,'deltas':rows,'truncated':truncated,'limit':limit}


def label_native_row(cmd,name):
    rows=cmd.get_session(names=name,partial=1)['names'];matches=[r for r in rows if r and r[0]==name]
    need(len(matches)==1 and len(matches[0])>5,'Expected exactly one complete native label row: '+name)
    row=matches[0];typed=native_typed(row)
    data=json.dumps(row[5],sort_keys=True,separators=(',',':'),allow_nan=False).encode()
    return {'typed':typed,'typed_sha256':hashlib.sha256(json.dumps(typed,separators=(',',':')).encode()).hexdigest(),
            'native_object_data_sha256':hashlib.sha256(data).hexdigest()}


def label_snapshot(cmd,packet,layout_module,scene,display=None):
    """Actual ordered label state, not glyph visibility or a raw-field waiver."""
    need(scene in ('Overview','Pocket'),'Unknown label scene')
    # Native execution always supplies its bound host recipe. Pure in-process
    # callers may derive the same current preset; never an old-position fallback.
    if display is None:items=annotation_items(packet,layout_module)
    else:verify_display_plan(packet,layout_module,display);items=display['items']
    preset=display['preset'] if display is not None else ANNOTATION_PRESET
    enabled=sorted(cmd.get_names('objects',enabled_only=1))
    snapshot={'scene':scene,'objects':{},'native_rows':{},'errors':[]}
    semantics={'scene':scene,'enabled_objects':enabled,'pose':{'id':packet['pose']['id'],'rank':packet['pose']['rank'],'score':packet['pose'].get('score'),'units':packet['score_units']},
               'plan_identity_contract':'declared-name-1; preserve actual native order; no PS/native ID/index/text identity heuristic',
               'expected_style':{'preset':preset,'label_sizes':{'annotations':preset['text_px'],'tags':preset['tag_px']},'float_labels':1},
               'objects':{},'leaders':None,'pixel_visibility':'NOT_ASSESSED; representation and object enabled state only'}
    snapshot['semantics']=semantics
    for name in ['annotations']+(['tags'] if items['tags'] else []):
        obj={'expected_ordered':items[name]};snapshot['objects'][name]=obj
        try:
            snapshot['native_rows'][name]=label_native_row(cmd,name)
            model=cmd.get_model(name,1);iteration=[]
            cmd.iterate(name,'iteration.append((index,ID,name,resn,chain,resi,alt,segi,label))',space={'iteration':iteration})
            obj['iteration_typed']=native_typed(iteration)
            obj['model_atoms_typed']=native_typed([{'index':a.index,'element':a.symbol,'hetatm':a.hetatm,'anchor_xyz':list(a.coord)} for a in model.atom])
            need(len(iteration)==len(model.atom),'Native label iteration/model count differs: '+name)
            model_by_index={}
            for atom in model.atom:
                need(type(atom.index) is int and atom.index not in model_by_index,'Duplicate/invalid native model index: '+name)
                model_by_index[atom.index]=atom
            actual=[];seen=set()
            for entry in iteration:
                need(len(entry)==9 and type(entry[0]) is int and entry[0] in model_by_index and entry[0] not in seen,'Missing/duplicate native label query index: '+name)
                seen.add(entry[0]);atom=model_by_index[entry[0]]
                actual.append({'index':entry[0],'id':entry[1],'name':entry[2],'resn':entry[3],'chain':entry[4],'resi':entry[5],'alt':entry[6],'segi':entry[7],'text':entry[8],
                               'element':atom.symbol,'hetatm':atom.hetatm,'anchor_xyz':list(atom.coord)})
            obj['actual_ordered']=actual
            need(seen==set(model_by_index),'Native label query/model identity coverage differs: '+name)
            identity=match_label_plan(name,items[name],actual,packet['rules']['xyz_tolerance_A']);obj['plan_identity_check']=identity
            reps=cmd.index(name+' and rep labels');styles={s:cmd.get_setting_tuple(s,name) for s in ('label_color','label_outline_color','label_size','label_shadow_mode','label_position')}
            styles['float_labels']=cmd.get_setting_tuple('float_labels')
            obj['native_styles_typed']=native_typed(styles)
            for setting,value in styles.items():
                need(type(value) in (list,tuple) and len(value)==2 and type(value[0]) is int and type(value[1]) in (list,tuple) and len(value[1])==(3 if setting=='label_position' else 1),'Missing/malformed native label style: '+setting)
                allowed=(bool,int,float) if setting=='float_labels' else (int,float)
                need(all(type(x) in allowed and math.isfinite(x) for x in value[1]),'Unavailable/nonfinite native label style: '+setting)
            object_type=cmd.get_type(name);states=cmd.count_states(name);label_atoms=cmd.count_atoms(name+' and rep labels')
            matches={**identity['checks'],
                     'representation_indices':reps==[(name,a['index']) for a in actual],
                     'representation_count':type(label_atoms) is int and label_atoms==len(items[name]),
                     'enabled':(name in enabled)==(scene=='Pocket'),'type':object_type=='object:molecule','states':type(states) is int and states==1,'no_annotation_bonds':len(model.bond)==0}
            obj['expected_matches']=matches
            semantics['objects'][name]={'actual_ordered':actual,'expected_ordered':items[name],'matched_by_declared_id':identity['matched_by_declared_id'],'representation_indices':reps,'label_atoms':label_atoms,'enabled':name in enabled,'type':object_type,'states':states,'styles':styles,
                                        'bonds':[{'index':list(b.index),'order':b.order} for b in model.bond]}
            if not all(matches.values()):snapshot['errors'].append(name+': '+','.join(k for k,v in matches.items() if not v))
        except Exception as exc:snapshot['errors'].append(name+': '+type(exc).__name__+': '+str(exc)[:1024])
    try:
        leader_exists='tag_leaders' in cmd.get_names('objects');need(leader_exists==bool(items['leader_links']),'Leader object presence differs from complete expected tag set')
        if leader_exists:
            snapshot['native_rows']['tag_leaders']=label_native_row(cmd,'tag_leaders')
            object_type=cmd.get_type('tag_leaders');states=cmd.count_states('tag_leaders')
            semantics['leaders']={'planned_links':items['leader_links'],'enabled':'tag_leaders' in enabled,'type':object_type,'states':states,
                                  'integrity':'entire typed native CGO row compared exactly; planned endpoints are source-bound display links, not measured contacts'}
            need(object_type=='object:cgo' and type(states) is int and states==1 and ('tag_leaders' in enabled)==(scene=='Pocket'),'Leader type/state/visibility differs')
        snapshot['legacy_summary']=annotation_snapshot(cmd,packet,display)
    except Exception as exc:snapshot['errors'].append('leader/legacy: '+type(exc).__name__+': '+str(exc)[:1024])
    try:snapshot['semantics_typed']=native_typed(semantics)
    except Exception as exc:snapshot['errors'].append('semantic encoding: '+type(exc).__name__+': '+str(exc)[:1024])
    snapshot['valid']=not snapshot['errors']
    return snapshot


class LabelLog:
    """Scene-matched evidence, bounded deltas, and strict raw equality BEFORE PNG."""
    def __init__(self,cmd,packet,run,mode,layout_module,display=None):
        need(mode in ('build','reopen'),'Unknown label diagnostic mode')
        self.cmd,self.packet,self.layout_module=cmd,packet,layout_module;self.records=[];self.mode=mode;self.display=display
        self.path=Path(run)/(mode+'-labels.json');need(not self.path.exists(),'Fresh label diagnostic only; no overwrite/retry');self.flush()
    def flush(self):
        data={'version':'matched-scene-labels-1','mode':self.mode,'raw_equality_required':True,'fields_ignored':[],
              'roundtrip_tolerance':0,'delta_limit_per_comparison':64,'records':self.records}
        raw=json.dumps(_camera_json(data),indent=2,allow_nan=False)+'\n'
        if len(raw.encode())>16*1024*1024:
            raw=json.dumps({'version':'matched-scene-labels-1','status':'FAIL','error':'Complete label snapshots exceed16MiB; no raw-row truncation or acceptance','records_captured':len(self.records)},indent=2)+'\n'
            temp=self.path.with_name(self.path.name+'.tmp');temp.write_text(raw);os.replace(temp,self.path);raise ValueError('Label diagnostic exceeds16MiB; compact refusal retained')
        temp=self.path.with_name(self.path.name+'.tmp');temp.write_text(raw);os.replace(temp,self.path)
    def capture(self,stage,scene,expected=None):
        record={'stage':stage,'scene':scene,'pass':False,'snapshot':None,'comparison':None}
        self.records.append(record)
        try:
            snapshot=label_snapshot(self.cmd,self.packet,self.layout_module,scene,display=self.display);record['snapshot']=snapshot
            record['pass']=snapshot['valid']
            if self.mode=='reopen' and expected is None:
                record['pass']=False;record['comparison_error']='Missing exact pre-save scene snapshot; roundtrip unknown'
            if expected is not None:
                comparison={'matched_scene':expected.get('scene')==scene,'raw_rows':{},'semantics':None,'legacy_summary':None}
                names=set(expected.get('native_rows',{}))|set(snapshot['native_rows'])
                for name in sorted(names):
                    a=expected.get('native_rows',{}).get(name);b=snapshot['native_rows'].get(name)
                    comparison['raw_rows'][name]=label_deltas(native_typed(None) if a is None else a['typed'],native_typed(None) if b is None else b['typed'])
                comparison['semantics']=label_deltas(expected.get('semantics_typed',native_typed(None)),snapshot.get('semantics_typed',native_typed(None)))
                comparison['legacy_summary']=label_deltas(native_typed(expected.get('legacy_summary')),native_typed(snapshot.get('legacy_summary')))
                comparison['pass']=bool(expected.get('valid') is True and comparison['matched_scene'] and comparison['semantics']['equal'] and comparison['legacy_summary']['equal'] and all(r['equal'] for r in comparison['raw_rows'].values()))
                record['comparison']=comparison;record['pass']=record['pass'] and comparison['pass']
        except Exception as exc:record['capture_error']=type(exc).__name__+': '+str(exc)[:1024]
        self.flush();return record['snapshot']
    def enforce(self):
        need(len(self.records)==2 and {r['scene'] for r in self.records}=={'Overview','Pocket'} and all(r['pass'] is True for r in self.records),'Matched-scene label integrity failed; typed rows/ordered semantics/per-field deltas retained; no PNG permitted')
    def scenes(self):
        self.enforce();return {r['scene']:r['snapshot'] for r in self.records}
    def receipt(self):return {'file':self.path.name,'sha256':sha(self.path),'version':'matched-scene-labels-1','raw_equality_required':True}


def build(cmd,packet,run,layout_module,camera_log,label_log):
    rules=packet['rules'];display=packet['display_annotations'];cmd.reinitialize();cmd.set('retain_order',1);cmd.set('pdb_retain_ids',1);cmd.set('auto_zoom',0)
    cmd.load(packet['receptor_path'],'rec',format='pdb',zoom=0);cmd.load(packet['ligand_path'],'lig',format='sdf',zoom=0,multiplex=0)
    cmd.unbond('rec','rec')
    for e in packet['receptor_edges']:cmd.bond('rec and id %d'%e['a'],'rec and id %d'%e['b'],order=4 if e['order']==1.5 else int(e['order']))
    for i,fragment in enumerate(packet['fragments']):
        serials=[n for k in fragment for n in packet['residues'][k]['serials']]
        cmd.select_list('_fragment','rec',serials,mode='id');cmd.create('cartoon_%03d'%i,'_fragment',1,1,zoom=0)
    cmd.delete('_fragment');cmd.create('surface_rec','rec',1,1,zoom=0);cmd.select_list('key_residues','rec',packet['key_serials'],mode='id')
    cmd.hide('everything','all');cmd.bg_color('white');cmd.set('orthoscopic',1);cmd.set('field_of_view',rules['field_of_view']);cmd.set('ray_opaque_background',1);cmd.set('antialias',2);cmd.viewport(rules['width'],rules['height'])
    cmd.color('gray85','cartoon_*');cmd.dss('cartoon_*',preserve=0);cmd.show('cartoon','cartoon_*')
    cmd.color('gray60','rec');cmd.show('sticks','lig');cmd.color('orange','lig and elem C')
    for element,color in [('N','blue'),('O','red'),('S','yellow'),('P','orange'),('F','green'),('Cl','green'),('H','white')]:cmd.color(color,'(lig or key_residues) and elem '+element)
    cmd.set_bond('stick_radius',rules['ligand_stick_radius_A'],'lig');cmd.set_bond('stick_radius',rules['key_stick_radius_A'],'rec')
    cmd.color('gray80','surface_rec');cmd.show('surface','surface_rec');cmd.set('transparency',1-rules['surface_opacity'],'surface_rec');cmd.disable('surface_rec')
    overview_request=packet['layout']['overview_raw_requested'];overview_plan=packet['layout']['overview']
    overview_immediate=camera_log.set('Overview.immediate_after_set_view',overview_request,overview_plan)
    cmd.scene('Overview','store',message='Full retained receptor and predicted pose; display secondary assignment only')
    overview=camera_log.capture('Overview.after_store',overview_request,overview_plan,overview_immediate);overview_state=scene_state(cmd,'Overview',packet)
    for i in range(len(packet['fragments'])):cmd.disable('cartoon_%03d'%i)
    cmd.enable('surface_rec');cmd.show('sticks','key_residues')
    pocket_request=packet['layout']['selected']['raw_requested_view'];pocket_plan=packet['layout']['selected']['view']
    pocket_immediate=camera_log.set('Pocket.immediate_after_set_view',pocket_request,pocket_plan)
    annotate(cmd,packet,layout_module,display);camera_log.capture('Pocket.after_annotations',pocket_request,pocket_plan,pocket_immediate)
    cmd.scene('Pocket','store',message=(run/'caption.txt').read_text())
    pocket=camera_log.capture('Pocket.after_store',pocket_request,pocket_plan,pocket_immediate);pocket_state=scene_state(cmd,'Pocket',packet)
    checks=validate_all(cmd,packet,display);labels=annotation_snapshot(cmd,packet,display)
    # Overview was created before annotation objects existed. Update its activity
    # explicitly so recalling it cannot retain Pocket-only labels/leaders.
    cmd.scene('Overview','recall',animate=0)
    camera_log.capture('Overview.recall_build',overview_request,overview_plan,overview)
    for name in ('annotations','tags','tag_leaders'):
        if name in cmd.get_names('objects'):cmd.disable(name)
    cmd.scene('Overview','store');camera_log.capture('Overview.after_updated_store',overview_request,overview_plan,overview);overview_state=scene_state(cmd,'Overview',packet)
    # Match exactly the same scene recalls used by the fresh reopen. Do not
    # compare disabled Overview native rows to enabled Pocket rows.
    for name in ('Overview','Pocket'):
        cmd.scene(name,'recall',animate=0)
        label_log.capture(name+'.pre_save_after_recall',name)
        camera_log.capture(name+'.pre_save_after_recall',overview_request if name=='Overview' else pocket_request,overview_plan if name=='Overview' else pocket_plan,overview if name=='Overview' else pocket)
    label_log.enforce()
    labels=label_log.scenes()['Pocket']['legacy_summary']
    cmd.save(str(run/'scene.pse'));camera_log.capture('Pocket.after_save',pocket_request,pocket_plan,pocket)
    return {'checks':checks,'views':{'Overview':overview,'Pocket':pocket},'scene_states':{'Overview':overview_state,'Pocket':pocket_state},'labels':labels,'label_roundtrip':label_log.receipt(),'PSE_sha256':sha(run/'scene.pse'),'annotation_claim':'virtual label anchors/CGO only; excluded from molecular counts','secondary_assignment':'native DSS on separate continuous display copies only'}


def view_equal(a,b):return len(a)==len(b)==18 and all(math.isfinite(x) and abs(x-y)<=1e-6 for x,y in zip(a,b))
def reopen(cmd,packet,run,camera_log,label_log):
    previous=json.loads((run/'build.json').read_bytes());need(previous['status']=='SOFTWARE_READBACK_CHECKED','Build not complete')
    need(sha(run/'scene.pse')==previous['result']['PSE_sha256'],'Own PSE changed')
    label_receipt=previous['result']['label_roundtrip'];label_file=run/'build-labels.json'
    need(label_receipt['file']==label_file.name and label_receipt['raw_equality_required'] is True and label_receipt['version']=='matched-scene-labels-1' and label_file.stat().st_size<=16*1024*1024 and sha(label_file)==label_receipt['sha256'],'Bound pre-save label snapshots missing/changed')
    before=json.loads(label_file.read_bytes());records=before['records']
    need(len(records)==2 and {r['scene'] for r in records}=={'Overview','Pocket'} and all(r['pass'] is True for r in records),'Both exact pre-save scenes required')
    expected={r['scene']:r['snapshot'] for r in records}
    rules=packet['rules'];cmd.reinitialize();cmd.viewport(rules['width'],rules['height']);cmd.load(str(run/'scene.pse'),format='pse')
    camera_log.capture('Pocket.default_after_PSE_load',packet['layout']['selected']['raw_requested_view'],packet['layout']['selected']['view'],previous['result']['views']['Pocket'])
    need(set(cmd.get_scene_list())=={'Overview','Pocket'},'Scene inventory changed');checks={}
    for name in ('Overview','Pocket'):
        cmd.scene(name,'recall',animate=0)
        label_log.capture(name+'.post_reopen_after_recall',name,expected[name])
        requested=packet['layout']['overview_raw_requested'] if name=='Overview' else packet['layout']['selected']['raw_requested_view']
        canonical=packet['layout']['overview'] if name=='Overview' else packet['layout']['selected']['view']
        camera_log.capture(name+'.recall_reopen',requested,canonical,previous['result']['views'][name])
        need(scene_state(cmd,name,packet)==previous['result']['scene_states'][name],name+' visibility restoration')
        checks[name]=validate_all(cmd,packet,packet['display_annotations'])
    # Collect both scenes before refusing any label-only mismatch. Entire typed
    # native rows, including all offsets, remain strict acceptance gates.
    label_log.enforce()
    need(abs(cmd.get_setting_float('transparency','surface_rec')-(1-rules['surface_opacity']))<=1e-6,'Surface opacity differs')
    if packet.get('_diagnostic')=='matched_scene_labels_no_export':
        need(not (run/'pocket.png').exists() and sha(run/'scene.pse')==previous['result']['PSE_sha256'],'Diagnostic must not export/modify the PSE')
        return {'checks':checks,'PSE_sha256':sha(run/'scene.pse'),'label_roundtrip':label_log.receipt(),'PNG_export':'NOT_REQUESTED_DIAGNOSTIC','visual':'NOT_ASSESSED; no PNG generated'}
    camera_log.capture('Pocket.before_export',packet['layout']['selected']['raw_requested_view'],packet['layout']['selected']['view'],previous['result']['views']['Pocket'])
    cmd.png(str(run/'pocket.png'),width=rules['width'],height=rules['height'],dpi=300,ray=1,quiet=0);cmd.sync()
    camera_log.capture('Pocket.after_export',packet['layout']['selected']['raw_requested_view'],packet['layout']['selected']['view'],previous['result']['views']['Pocket'])
    raw=(run/'pocket.png').read_bytes();need(raw.startswith(b'\x89PNG\r\n\x1a\n') and struct.unpack('>II',raw[16:24])==(rules['width'],rules['height']),'PNG dimensions/header')
    need(sha(run/'scene.pse')==previous['result']['PSE_sha256'],'PSE modified by reopen')
    return {'checks':checks,'PSE_sha256':sha(run/'scene.pse'),'PNG_sha256':sha(run/'pocket.png'),'label_roundtrip':label_log.receipt(),'visual':'NOT_ASSESSED; pixels must be inspected independently'}


def main():
    # Only this explicit private headless invocation imports PyMOL.
    import pymol
    from pymol import cmd
    mode=os.environ.get('AIDD_PYMOL_MODE');run=Path(os.environ['AIDD_PYMOL_RUN']);started=time.monotonic();receipt={'status':'FAIL','mode':mode};camera_log=None;label_log=None
    try:
        need(mode in ('build','reopen') and not (run/(mode+'.json')).exists(),'Fresh explicit worker stage required')
        packet=json.loads((run/'packet.json').read_bytes());binding_checks(packet)
        need('_diagnostic' not in packet or packet['_diagnostic']=='matched_scene_labels_no_export','Unsupported private diagnostic')
        need(sha(run/'packet.json')==json.loads((run/'packet-binding.json').read_bytes())['sha256'],'Packet drift')
        need(Path(sys.prefix)==Path(packet['runtime']['prefix']) and Path(os.environ['HOME'])==run/(mode+'-home') and Path.cwd()==run/(mode+'-cwd'),'Runtime/startup isolation mismatch')
        need(pymol.__file__ in packet['bindings'] and Path(pymol.__file__).parent==Path(packet['runtime']['module_dir']),'Loaded PyMOL module not bound to explicit runtime')
        # PyMOL -r uses its global namespace: __file__ belongs to PyMOL, while
        # __script__ is the actual current script. Use the explicit bound path.
        layout_path=Path(os.environ['AIDD_PYMOL_SCRIPT']).with_name('_pymol_layout.py')
        need(str(layout_path) in packet['bindings'],'Unbound trusted layout module')
        layout_module=runpy.run_path(str(layout_path))
        need(layout_module['RULES']==packet['rules'],'Style/rules drift')
        verify_display_plan(packet,layout_module,packet['display_annotations'])
        camera_log=CameraLog(cmd,run,mode,layout_module['canonical_view'],packet['rules']['field_of_view'])
        label_log=LabelLog(cmd,packet,run,mode,layout_module,display=packet['display_annotations'])
        result=build(cmd,packet,run,layout_module,camera_log,label_log) if mode=='build' else reopen(cmd,packet,run,camera_log,label_log)
        binding_checks(packet);receipt.update(status='SOFTWARE_READBACK_CHECKED',result=result,version=list(cmd.get_version()),python=sys.version,pymol_module=pymol.__file__,argv=sys.argv,packet_sha256=sha(run/'packet.json'))
    except Exception as exc:receipt.update(error_type=type(exc).__name__,error=str(exc),traceback=traceback.format_exc())
    finally:
        receipt['wall_seconds']=time.monotonic()-started
        if camera_log is not None:receipt['camera_diagnostics']={'file':camera_log.path.name,'sha256':sha(camera_log.path),'data':json.loads(camera_log.path.read_bytes())}
        if label_log is not None:receipt['label_diagnostics']=label_log.receipt()
        if mode in ('build','reopen'):
            with (run/(mode+'.json')).open('x') as f:f.write(json.dumps(receipt,indent=2,allow_nan=False)+'\n')
    cmd.quit(0 if receipt['status']=='SOFTWARE_READBACK_CHECKED' else 1)


if os.environ.get('AIDD_PYMOL_WORKER')=='1' and os.environ.get('AIDD_PYMOL_SCRIPT') and globals().get('__script__')==os.environ['AIDD_PYMOL_SCRIPT']:main()
