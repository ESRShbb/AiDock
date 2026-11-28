"""Private, first-party frozen display rules; pure math, never molecular analysis."""
import math
import struct
import textwrap

RULES={
    'version':'pymol-private-1','width':1800,'height':1350,'plot_width':1240,
    'field_of_view':20.,'padding_A':4.,'margin_px':64,'header_px':120,'footer_px':120,
    'candidates':[[0,-25],[60,-25],[120,-25],[180,-25],[240,-25],[300,-25],[0,25],[60,25],[120,25],[180,25],[240,25],[300,25]],
    'tag_offsets_px':[[0,0],[0,-28],[28,0],[0,28],[-28,0],[28,-28],[-28,28],[56,0],[-56,0]],
    'tag_box_px':[40,26],'legend_font_px':20,'legend_wrap_characters':42,'legend_line_px':24,
    'label_position':[0,0,0],'label_centering_assumption':'Native centered atom labels; must be confirmed by actual dev pixels',
    'max_occluded_fraction':.20,'occlusion_radius_px':7.,'occlusion_front_A':.2,
    'max_ligand_samples':2048,'max_proxy_pairs':2500000,'max_key_residues':64,
    'surface_opacity':.15,'ligand_stick_radius_A':.22,'key_stick_radius_A':.12,
    'process_seconds':600,'stream_cap_bytes':262144,'xyz_tolerance_A':.0001,
    'candidate_rays':0,'final_rays':1,'build_processes':1,'reopen_processes':1,
    'camera_contract':{'version':'orthographic-binary32-1','request_serialization':'IEEE754 binary32 before native set_view','field17':'positive FOV; native orthoscopic=1 must be observed','observed_values':'never normalized','view_tolerance':1e-6},
    'claim':'Layout proxies only; no scientific or actual visual PASS'
}


def dot(a,b):return sum(x*y for x,y in zip(a,b))
def finite3(p):return isinstance(p,(list,tuple)) and len(p)==3 and all(type(x) in (int,float) and math.isfinite(x) for x in p)
def orthographic_fields(view):
    try:valid=isinstance(view,(list,tuple)) and len(view)==18 and all(type(x) in (int,float) and math.isfinite(x) for x in view)
    except OverflowError:valid=False
    if not valid:raise ValueError('Camera requires18 finite numeric fields, not bool/string')
    if view[17]!=RULES['field_of_view'] or view[17]<=0:raise ValueError('Expected positive-FOV orthographic convention; native settings still must be verified')
    if view[11]>=0 or not 0<view[15]<view[16]:raise ValueError('Invalid camera distance/clipping planes')
    return view
def canonical_view(view):
    """Serialize REQUESTS only; never call this on observed native evidence."""
    orthographic_fields(view)
    try:result=[struct.unpack('>f',struct.pack('>f',x))[0] for x in view]
    except (OverflowError,struct.error) as exc:raise ValueError('Camera is not finite-representable as IEEEbinary32') from exc
    orthographic_fields(result)
    return result
def number_text(value):
    if value is None:return 'not_assessed'
    if type(value) not in (int,float) or not math.isfinite(value):raise ValueError('Score must be finite number or null; bool is not a score')
    return str(value)
def identity_text(r):
    return '{}:{}{} {} [model={},segment={}]'.format(r['chain'] or '<blank>',r['number'],r['insertion'],r['resname'],r['source_model'] if r['source_model'] is not None else '<none>',r['source_TER_segment'])
def sorted_keys(residues,keys):
    return sorted(keys,key=lambda k:(residues[k]['chain'],residues[k]['number'],residues[k]['insertion'],residues[k]['resname'],str(residues[k]['source_model']),residues[k]['source_TER_segment'],k))
def legend(residues,keys):
    result=[];y=190
    for i,k in enumerate(sorted_keys(residues,keys)):
        tag='R%02d'%(i+1);text=tag+' = '+identity_text(residues[k])
        lines=textwrap.wrap(text,width=RULES['legend_wrap_characters'],break_long_words=True,break_on_hyphens=False)
        result.append({'key':k,'tag':tag,'identity':identity_text(residues[k]),'lines':lines,'x':(RULES['plot_width']+RULES['width'])/2,'y':y})
        y+=len(lines)*RULES['legend_line_px']+12
    return result,y<=RULES['height']-RULES['footer_px']


def basis(yaw,pitch):
    y,p=math.radians(yaw),math.radians(pitch);c,s,cp,sp=math.cos(y),math.sin(y),math.cos(p),math.sin(p)
    return [[c,0,s],[sp*s,cp,-sp*c],[-cp*s,sp,cp*c]]
def camera(frame,full,yaw,pitch):
    if not frame or not full or any(not finite3(p) for p in frame+full):raise ValueError('Finite nonempty coordinate arrays required')
    rows=basis(yaw,pitch);rot=[[dot(row,p) for row in rows] for p in frame]
    low=[min(p[k] for p in rot) for k in range(3)];high=[max(p[k] for p in rot) for k in range(3)]
    center=[(a+b)/2 for a,b in zip(low,high)];h=RULES['height'];w=RULES['width']
    half=max((high[0]-low[0]+2*RULES['padding_A'])*h/(RULES['plot_width']-2*RULES['margin_px'])/2,
             (high[1]-low[1]+2*RULES['padding_A'])*h/(h-RULES['header_px']-RULES['footer_px'])/2)
    depth=[dot(rows[2],p)-center[2] for p in full]
    distance=max(half/math.tan(math.radians(RULES['field_of_view']/2)),max(depth)+20)
    scale=h/(2*distance*math.tan(math.radians(RULES['field_of_view']/2)))
    center[0]+=(w-RULES['plot_width'])/(2*scale)
    origin=[sum(rows[j][k]*center[j] for j in range(3)) for k in range(3)]
    # PyMOL's documented column-major rotation, camera translation, model origin,
    # front/rear distances and POSITIVE FOV candidate for orthographic projection.
    # Actual native orthoscopic/FOV readbacks remain mandatory, not presumed.
    return [rows[j][i] for i in range(3) for j in range(3)]+[0.,0.,-distance]+origin+[max(.1,distance-max(depth)-10),distance-min(depth)+10,RULES['field_of_view']]


def project(p,view):
    orthographic_fields(view)
    q=[p[k]-view[12+k] for k in range(3)]
    r=[sum(view[3*k+j]*q[k] for k in range(3))+view[9+j] for j in range(3)]
    scale=RULES['height']/(2*abs(view[11])*math.tan(math.radians(abs(view[17])/2)))
    return [RULES['width']/2+r[0]*scale,RULES['height']/2-r[1]*scale,r[2]-view[11],-r[2]]


def unproject_pixel(x,y,depth,view):
    orthographic_fields(view)
    scale=RULES['height']/(2*abs(view[11])*math.tan(math.radians(abs(view[17])/2)))
    r=[(x-RULES['width']/2)/scale-view[9],(RULES['height']/2-y)/scale-view[10],depth]
    # Binary32 narrowing makes the stored rotation slightly non-orthonormal.
    # Use its actual inverse, not a transpose pretending it is still exact.
    a,b,c=view[0],view[3],view[6];d,e,f=view[1],view[4],view[7];g,h,i=view[2],view[5],view[8]
    determinant=a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
    if determinant==0:raise ValueError('Singular camera matrix')
    inverse=[[e*i-f*h,c*h-b*i,b*f-c*e],[f*g-d*i,a*i-c*g,c*d-a*f],[d*h-e*g,b*g-a*h,a*e-b*d]]
    return [view[12+k]+sum(inverse[k][j]*r[j] for j in range(3))/determinant for k in range(3)]
def overlap(a,b):return a[0]<b[2] and a[2]>b[0] and a[1]<b[3] and a[3]>b[1]
def clipped(p,view):
    m=RULES['margin_px']
    return not (m<=p[0]<=RULES['plot_width']-m and RULES['header_px']<=p[1]<=RULES['height']-RULES['footer_px'] and view[15]<=p[3]<=view[16])


def tag_layout(anchors,ligand,view):
    width,height=RULES['tag_box_px'];boxes=[];tags=[];collisions=over_ligand=0;offset_sum=0
    ligand_box=[min(p[0] for p in ligand)-8,min(p[1] for p in ligand)-8,max(p[0] for p in ligand)+8,max(p[1] for p in ligand)+8]
    for anchor in anchors:
        source=project(anchor['xyz'],view);choices=[]
        for index,(dx,dy) in enumerate(RULES['tag_offsets_px']):
            x,y=source[0]+dx,source[1]+dy;box=[x-width/2,y-height/2,x+width/2,y+height/2]
            bad=box[0]<RULES['margin_px'] or box[2]>RULES['plot_width']-RULES['margin_px'] or box[1]<RULES['header_px'] or box[3]>RULES['height']-RULES['footer_px']
            hits=sum(overlap(box,b) for b in boxes);lig=overlap(box,ligand_box)
            choices.append(((int(bad),hits,int(lig),index),box,x,y))
        cost,box,x,y=min(choices,key=lambda item:item[0]);boxes.append(box);collisions+=cost[1]+cost[0];over_ligand+=cost[2];offset_sum+=cost[3]
        tags.append(dict(anchor,pixel=[x,y],label_xyz=unproject_pixel(x,y,source[2],view),box=box,offset_index=cost[3]))
    return tags,collisions,over_ligand,offset_sum


def segment_distance(p,a,b):
    dx,dy=b[0]-a[0],b[1]-a[1];n=dx*dx+dy*dy
    t=0 if n==0 else max(0,min(1,((p[0]-a[0])*dx+(p[1]-a[1])*dy)/n))
    return math.hypot(p[0]-a[0]-t*dx,p[1]-a[1]-t*dy),a[2]+t*(b[2]-a[2])


def evaluate(view,ligand,ligand_bonds,key_atoms,key_bonds,anchors,index):
    raw_requested_view=list(view);view=canonical_view(view)
    projected=[project(a['xyz'],view) for a in ligand];clipping=sum(clipped(p,view) for p in projected)
    samples=list(projected)
    for b in ligand_bonds:samples.append(project([(x+y)/2 for x,y in zip(ligand[b['a']]['xyz'],ligand[b['b']]['xyz'])],view))
    if len(samples)>RULES['max_ligand_samples'] or len(samples)*len(key_bonds)>RULES['max_proxy_pairs']:
        return {'index':index,'view':view,'raw_requested_view':raw_requested_view,'canonical_view':view,'accepted':False,'reasons':['proxy_resource_limit'],'cost':[10**9,index],'tags':[]}
    key_points={a['serial']:project(a['xyz'],view) for a in key_atoms};occluded=0
    for p in samples:
        for b in key_bonds:
            distance,z=segment_distance(p,key_points[b['a']],key_points[b['b']])
            if distance<RULES['occlusion_radius_px'] and z>p[2]+RULES['occlusion_front_A']:occluded+=1;break
    tags,collisions,over_ligand,offsets=tag_layout(anchors,projected,view)
    fraction=occluded/len(samples);reasons=[]
    if clipping:reasons.append('ligand_clipped')
    if collisions:reasons.append('tag_collision_or_clipping')
    if over_ligand:reasons.append('tag_over_ligand_extent')
    if fraction>RULES['max_occluded_fraction']:reasons.append('key_stick_occlusion_proxy')
    return {'index':index,'view':view,'raw_requested_view':raw_requested_view,'canonical_view':view,'accepted':not reasons,'reasons':reasons,'tags':tags,
            'clipped_ligand_atoms':clipping,'tag_collisions':collisions,'tag_ligand_overlaps':over_ligand,'occluded_samples':occluded,'samples':len(samples),'occluded_fraction':fraction,
            'cost':[clipping,collisions,over_ligand,round(fraction*1000000),offsets,index]}


def override_view(override):
    if override is None:return None
    if type(override) is not dict or set(override)!={'view','reason'} or type(override['reason']) is not str or not override['reason'].strip():raise ValueError('Override needs only view and nonempty reason')
    view=override['view']
    if type(view) is not list:raise ValueError('Unsupported manual orthoscopic camera')
    orthographic_fields(view);canonical_view(view)
    rows=[[view[3*k+j] for k in range(3)] for j in range(3)]
    if any(abs(dot(rows[i],rows[j])-(1 if i==j else 0))>1e-6 for i in range(3) for j in range(3)):raise ValueError('Manual view rotation is not orthonormal')
    determinant=rows[0][0]*(rows[1][1]*rows[2][2]-rows[1][2]*rows[2][1])-rows[0][1]*(rows[1][0]*rows[2][2]-rows[1][2]*rows[2][0])+rows[0][2]*(rows[1][0]*rows[2][1]-rows[1][1]*rows[2][0])
    if determinant<0:raise ValueError('Mirrored manual camera refused')
    return view


def choose(packet,override=None):
    manual_view=override_view(override)
    ligand=packet['pose']['atoms'];key_atoms=[a for a in packet['atoms'] if a['serial'] in set(packet['key_serials'])]
    key_set=set(packet['key_serials']);key_bonds=[b for b in packet['receptor_edges'] if b['a'] in key_set and b['b'] in key_set]
    by_serial={a['serial']:a for a in packet['atoms']};entries,fits=legend(packet['residues'],packet['key_residue_keys'])
    full=[a['xyz'] for a in packet['atoms']]+[a['xyz'] for a in ligand]
    overview_raw=camera(full,full,0,25);overview=canonical_view(overview_raw)
    if len(entries)>RULES['max_key_residues']:
        return {'candidates':[],'selected':{'index':None,'view':overview,'raw_requested_view':overview_raw,'canonical_view':overview,'tags':[],'accepted':False,'reasons':['key_residue_capacity'],'cost':[]},
                'legend':entries,'legend_fits':False,'status':'NEEDS_REVIEW','manual_override':override is not None,'override':override,'overview':overview,'overview_raw_requested':overview_raw,
                'claim':'Candidate evaluation not run: capacity gate; every identity retained; no scientific failure inferred'}
    anchors=[]
    for row in entries:
        r=packet['residues'][row['key']];source=[by_serial[n]['xyz'] for n in r['serials']]
        xyz=by_serial[r['atom_names']['CA']]['xyz'] if 'CA' in r['atom_names'] else [sum(p[k] for p in source)/len(source) for k in range(3)]
        anchors.append({'key':row['key'],'tag':row['tag'],'xyz':xyz})
    frame=[a['xyz'] for a in ligand+key_atoms]
    candidates=[evaluate(camera(frame,full,y,p),ligand,packet['pose']['bonds'],key_atoms,key_bonds,anchors,i) for i,(y,p) in enumerate(RULES['candidates'])]
    chosen=min(candidates,key=lambda c:tuple(c['cost']));manual=False
    if manual_view is not None:
        chosen=evaluate(manual_view,ligand,packet['pose']['bonds'],key_atoms,key_bonds,anchors,12);manual=True
    capacity=fits and len(entries)<=RULES['max_key_residues']
    return {'candidates':candidates,'selected':chosen,'legend':entries,'legend_fits':capacity,
            'status':'PROXY_ACCEPTABLE_VISUAL_PENDING' if chosen['accepted'] and capacity else 'NEEDS_REVIEW',
            'manual_override':manual,'override':override,'overview':overview,'overview_raw_requested':overview_raw,
            'claim':'Transparent surface, anti-aliasing, true label glyphs and hidden-surface pixels are NOT measured; visual assessment required'}
