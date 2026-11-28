"""First-party display geometry. No molecular states or source coordinates change.

The exterior is a sampled union of explicit display-radius spheres. Shared
grid-edge roots and canonical face contours avoid internal diagonal vertices;
connectivity is computed, not copied from polygon tables. This is a bounded illustration, not a solvent/energy
calculation. Backbone ribbons follow supplied alpha carbons, never ideal helices.
"""
from array import array
from itertools import product
import math

from ._inputs import refuse
from aidd_docking.entry._io import EntryError

RADII={'H':1.20,'D':1.20,'C':1.70,'N':1.55,'O':1.52,'F':1.47,
       'P':1.80,'S':1.80,'Cl':1.75,'Br':1.85,'I':1.98}
MESH_SPACING=0.9
MAX_GRID_POINTS=900000
MAX_CELLS=400000
MAX_VERTICES=60000
MAX_TRIANGLES=120000


def sub(a,b):return [x-y for x,y in zip(a,b)]
def add(a,b):return [x+y for x,y in zip(a,b)]
def mul(a,s):return [x*s for x in a]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def unit(a):
    n=math.sqrt(dot(a,a))
    return None if n<1e-10 else mul(a,1/n)


def torsion(a,b,c,d):
    axis=unit(sub(c,b))
    if axis is None:return None
    u=sub(a,b);v=sub(d,c);u=unit(sub(u,mul(axis,dot(u,axis))));v=unit(sub(v,mul(axis,dot(v,axis))))
    if u is None or v is None:return None
    return (math.degrees(math.atan2(dot(cross(axis,u),v),dot(u,v)))+180)%360-180


def secondary(fragment,residues,atoms):
    """Local torsion-supported display classes, explicitly NOT DSSP or H bonds."""
    raw=[];angles=[]
    for i,key in enumerate(fragment):
        names=residues[key]['atom_names']
        phi=psi=None
        if i:
            p=residues[fragment[i-1]]['atom_names']
            phi=torsion(atoms[p['C']]['xyz'],atoms[names['N']]['xyz'],atoms[names['CA']]['xyz'],atoms[names['C']]['xyz'])
        if i+1<len(fragment):
            p=residues[fragment[i+1]]['atom_names']
            psi=torsion(atoms[names['N']]['xyz'],atoms[names['CA']]['xyz'],atoms[names['C']]['xyz'],atoms[p['N']]['xyz'])
        kind='coil'
        if phi is not None and psi is not None:
            if -100<=phi<=-30 and -85<=psi<=0:kind='helix_like'
            elif -180<=phi<=-70 and (90<=psi<=180 or psi<=-150):kind='strand_like'
        raw.append(kind);angles.append({'residue_key':key,'phi':phi,'psi':psi})
    result=['coil']*len(raw);i=0
    while i<len(raw):
        end=i+1
        while end<len(raw) and raw[end]==raw[i]:end+=1
        minimum=3 if raw[i]=='helix_like' else 2
        if raw[i]!='coil' and end-i>=minimum:result[i:end]=[raw[i]]*(end-i)
        i=end
    return result,angles


def ribbon_mesh(fragments,residues,atoms):
    vertices=[];faces=[];kinds=[];classes=[]
    for fragment in fragments:
        if len(fragment)<2:continue
        classified,angles=secondary(fragment,residues,atoms)
        classes.extend(dict(row,display_class=k) for row,k in zip(angles,classified))
        ca=[atoms[residues[k]['atom_names']['CA']]['xyz'] for k in fragment]
        # Hermite tangents from observed neighbours; interpolation stops at every
        # declared fragment boundary and never creates a missing residue.
        tangents=[mul(sub(ca[min(i+1,len(ca)-1)],ca[max(0,i-1)]),.5) for i in range(len(ca))]
        start=len(vertices);samples=[]
        for i in range(len(ca)-1):
            for step in range(4):
                t=step/4;t2=t*t;t3=t2*t
                point=add(add(mul(ca[i],2*t3-3*t2+1),mul(ca[i+1],-2*t3+3*t2)),add(mul(tangents[i],t3-2*t2+t),mul(tangents[i+1],t3-t2)))
                samples.append((point,i,t))
        samples.append((ca[-1],len(ca)-1,0))
        last_side=None
        for j,(point,i,t) in enumerate(samples):
            tangent=unit(sub(samples[min(j+1,len(samples)-1)][0],samples[max(j-1,0)][0]))
            if tangent is None:refuse('PRESENT_GEOMETRY','Degenerate alpha-carbon ribbon path')
            names=residues[fragment[i]]['atom_names'];co=sub(atoms[names['O']]['xyz'],atoms[names['C']]['xyz'])
            side=unit(sub(co,mul(tangent,dot(co,tangent))))
            if side is None:refuse('PRESENT_GEOMETRY','Backbone orientation cannot support a faithful ribbon')
            if last_side is not None and dot(side,last_side)<0:side=mul(side,-1)
            last_side=side;normal=unit(cross(tangent,side));kind=classified[i]
            width={'helix_like':.65,'strand_like':1.0,'coil':.18}[kind]
            if kind=='strand_like' and (i+1==len(fragment) or classified[i+1]!='strand_like'):
                width=(1.45*(1-t)+.08*t)
            for a,b in ((-1,-1),(1,-1),(1,1),(-1,1)):
                vertices.append(add(point,add(mul(side,a*width),mul(normal,b*.09))))
            if j:
                previous=start+(j-1)*4;current=start+j*4
                for q in range(4):
                    n=(q+1)%4;faces.extend([[previous+q,previous+n,current+n],[previous+q,current+n,current+q]]);kinds.extend([kind,kind])
        end=len(vertices)-4
        faces.extend([[start,start+2,start+1],[start,start+3,start+2],[end,end+1,end+2],[end,end+2,end+3]]);kinds.extend(['coil']*4)
    if len(vertices)>30000 or len(faces)>60000:refuse('PRESENT_LIMIT','Ribbon geometry cap exceeded')
    return {'vertices':vertices,'faces':faces,'face_classes':kinds,'secondary':classes,
            'method':'Observed CA Hermite strips, four subdivisions; source carbonyl orientation, no idealized helix/loop placement',
            'secondary_method':{'name':'first-party local backbone phi/psi display heuristic','helix_phi':[-100,-30],'helix_psi':[-85,0],'helix_min_run':3,
                                'strand_phi':[-180,-70],'strand_psi':'[90,180] or <=-150','strand_min_run':2,'unknown':'coil; unassigned, not experimentally identified coil',
                                'claim':'Geometry-supported glyphs only; not DSSP, experimental secondary structure or interaction H-bond evidence'}}


def _face_contours(corners,values):
    """One cyclic square face; invariant under its rotations/reversal.

    Alternating signs use the bilinear saddle (a*c-b*d)/(a-b+c-d).
    An exactly zero saddle is nonnegative, just like an exactly zero lattice
    sample. Pair the two edges incident to each corner opposite that saddle
    sign. Both cells see the same four samples and hence identical segments.
    This resolves display connectivity, not exact sphere-union topology.
    """
    signs=[v<0 for v in values]
    crossed={i:tuple(sorted((corners[i],corners[(i+1)%4]))) for i in range(4) if signs[i]!=signs[(i+1)%4]}
    if not crossed:return (),False
    if len(crossed)==2:return (tuple(crossed.values()),),False
    if len(crossed)!=4:refuse('PRESENT_GEOMETRY','Unsupported face contour parity')
    a,b,c,d=values;q=a-b+c-d
    if q==0:refuse('PRESENT_GEOMETRY','Undefined alternating-face saddle')
    saddle_negative=(a*c-b*d)*q<0
    return tuple((crossed[(i-1)%4],crossed[i]) for i in range(4) if signs[i]!=saddle_negative),True


def _contour_loops(segments):
    """Extract every cell contour, not a largest-loop or top-N subset."""
    adjacent={}
    for a,b in segments:
        adjacent.setdefault(a,[]).append(b);adjacent.setdefault(b,[]).append(a)
    if any(len(v)!=2 or len(set(v))!=2 for v in adjacent.values()):refuse('PRESENT_GEOMETRY','Cell contour must have degree two at every grid edge')
    remaining=set(adjacent);loops=[]
    while remaining:
        start=min(remaining);previous=None;current=start;loop=[]
        while True:
            if current not in remaining:refuse('PRESENT_GEOMETRY','Cell contour repeats before closure')
            remaining.remove(current);loop.append(current)
            choices=sorted(adjacent[current]);following=choices[0] if choices[0]!=previous else choices[1]
            if following==start:break
            previous,current=current,following
        if len(loop)<3:refuse('PRESENT_GEOMETRY','Cell contour has no supported area')
        loops.append(loop)
    return loops


def _triangulate_loop(ids,vertices,normals):
    """Ear-clip a simple projected contour using ONLY its edge-root vertices.

    Try coordinate projections in descending signed-area magnitude. Unsupported
    self-overlap, coincident roots or degeneracy refuses the whole mesh rather
    than dropping a face, adding an off-surface centre or guessing a fan.
    """
    if len(set(ids))!=len(ids):refuse('PRESENT_GEOMETRY','Coincident grid-corner roots make an ambiguous cell contour')
    origin=vertices[ids[0]];area=[0.,0.,0.]
    for i,a in enumerate(ids):area=add(area,cross(sub(vertices[a],origin),sub(vertices[ids[(i+1)%len(ids)]],origin)))
    outward=[sum(normals[i][k] for i in ids) for k in range(3)]
    facing=dot(area,outward)
    if facing==0:refuse('PRESENT_GEOMETRY','Contour orientation cannot be supported by exterior normals')
    if facing<0:ids=list(reversed(ids))
    def turn(a,b,c):return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
    def on(a,b,p):return turn(a,b,p)==0 and all(min(a[k],b[k])<=p[k]<=max(a[k],b[k]) for k in range(2))
    def intersects(a,b,c,d):
        x,y,z,w=turn(a,b,c),turn(a,b,d),turn(c,d,a),turn(c,d,b)
        return (x*y<0 and z*w<0) or on(a,b,c) or on(a,b,d) or on(c,d,a) or on(c,d,b)
    for axis in sorted(range(3),key=lambda k:(-abs(area[k]),k)):
        axes=[k for k in range(3) if k!=axis];points={i:[vertices[i][k] for k in axes] for i in ids}
        signed=sum(points[a][0]*points[ids[(j+1)%len(ids)]][1]-points[ids[(j+1)%len(ids)]][0]*points[a][1] for j,a in enumerate(ids))
        if signed==0:continue
        if any(intersects(points[ids[i]],points[ids[(i+1)%len(ids)]],points[ids[j]],points[ids[(j+1)%len(ids)]])
               for i in range(len(ids)) for j in range(i+1,len(ids)) if j!=i+1 and not (i==0 and j==len(ids)-1)):continue
        sign=1 if signed>0 else -1;pending=list(ids);triangles=[]
        while len(pending)>3:
            found=False
            for i,b in enumerate(pending):
                a,c=pending[i-1],pending[(i+1)%len(pending)];pa,pb,pc=points[a],points[b],points[c]
                if sign*turn(pa,pb,pc)<=0:continue
                if any(all(sign*turn(x,y,points[p])>=0 for x,y in ((pa,pb),(pb,pc),(pc,pa))) for p in pending if p not in (a,b,c)):continue
                triangles.append([a,b,c]);pending.pop(i);found=True;break
            if not found:break
        if len(pending)!=3:continue
        triangles.append(pending)
        if any(dot(n:=cross(sub(vertices[b],vertices[a]),sub(vertices[c],vertices[a])),n)<1e-16 for a,b,c in triangles):continue
        return triangles
    refuse('PRESENT_GEOMETRY','No faithful simple projection for complete cell contour')


def _closed_topology(vertices,faces):
    """Require closed, consistently oriented edge AND vertex links, not holes."""
    edges={};links={};seen=set()
    for face in faces:
        key=tuple(sorted(face))
        if key in seen:refuse('PRESENT_GEOMETRY','Duplicate exterior triangle')
        seen.add(key)
        for i,a in enumerate(face):
            b,c=face[(i+1)%3],face[(i+2)%3];key=tuple(sorted((a,b)))
            count,direction=edges.get(key,(0,0));edges[key]=(count+1,direction+(1 if a<b else -1))
            link=links.setdefault(a,{});link.setdefault(b,[]).append(c);link.setdefault(c,[]).append(b)
    if len(links)!=len(vertices) or any(count!=2 or direction!=0 for count,direction in edges.values()):refuse('PRESENT_GEOMETRY','Exterior mesh has an open, nonmanifold or inconsistently oriented edge')
    for link in links.values():
        if any(len(v)!=2 or len(set(v))!=2 for v in link.values()):refuse('PRESENT_GEOMETRY','Exterior mesh vertex link is not a cycle')
        visited=set();pending=[min(link)]
        while pending:
            p=pending.pop()
            if p in visited:continue
            visited.add(p);pending.extend(n for n in link[p] if n not in visited)
        if len(visited)!=len(link):refuse('PRESENT_GEOMETRY','Exterior mesh has a disconnected vertex link')
    return {'closed_oriented_manifold':True,'edges':len(edges),'vertices':len(vertices),'triangles':len(faces)}


def vdw_mesh(atoms,*,spacing=MESH_SPACING,max_points=MAX_GRID_POINTS,max_faces=MAX_TRIANGLES):
    """Exterior-only sphere-union isosurface, using shared grid-edge contours.

    Positive lattice samples reachable from the padded boundary define exterior.
    Enclosed unsampled cavities are not promoted to external surface. Mesh error
    is resolution-dependent; no exact analytical-area/topology claim is made.
    """
    progress={'phase':'input','input_atoms':len(atoms),'vertices_completed':0,'triangles_completed':0,'cells_completed':0,'root_requests':0,'root_cache_hits':0,'ambiguous_faces':0,'contour_loops':0,'complete':False}
    def stop(code,message):raise EntryError(code,message,stage='presentation',evidence={'mesh':dict(progress)})
    if type(spacing) not in (int,float) or not .5<=spacing<=1.0 or not atoms:stop('PRESENT_GEOMETRY','VDW mesh needs atoms and spacing0.5..1.0A')
    spheres=[]
    for a in atoms:
        if a['element'] not in RADII:stop('PRESENT_STRUCTURE_ELEMENT','No declared display radius for '+str(a['element']))
        xyz=a['xyz']
        if len(xyz)!=3 or any(type(x) not in (int,float) or not math.isfinite(x) for x in xyz):stop('PRESENT_GEOMETRY','Mesh requires finite numeric triples')
        spheres.append((xyz,RADII[a['element']]))
    low=[math.floor(min(p[k]-r for p,r in spheres)/spacing)-1 for k in range(3)]
    high=[math.ceil(max(p[k]+r for p,r in spheres)/spacing)+1 for k in range(3)]
    dims=[high[k]-low[k]+1 for k in range(3)];nx,ny,nz=dims;sy=nx;sz=nx*ny;total=nx*ny*nz
    progress.update(phase='lattice',grid_points=total)
    if total>max_points:stop('PRESENT_LIMIT','Exterior mesh lattice exceeds point cap; no silent coarse fallback')
    origin=[x*spacing for x in low];field={};outside=bytearray(total)
    def index(x,y,z):return x+sy*y+sz*z
    def point(i):
        z,rem=divmod(i,sz);y,x=divmod(rem,nx);return [origin[0]+x*spacing,origin[1]+y*spacing,origin[2]+z*spacing]
    # Evaluate only a bounded support around each sphere. A missing sample is
    # strictly positive and cannot hide an inside sample at this resolution.
    work=0
    for p,r in spheres:
        reach=r+2*spacing
        lo=[max(0,math.floor((p[k]-reach-origin[k])/spacing)) for k in range(3)]
        hi=[min(dims[k]-1,math.ceil((p[k]+reach-origin[k])/spacing)) for k in range(3)]
        work+=(hi[0]-lo[0]+1)*(hi[1]-lo[1]+1)*(hi[2]-lo[2]+1)
        progress.update(phase='field',field_evaluations_bound=work)
        if work>20000000:stop('PRESENT_LIMIT','Mesh field evaluation cap exceeded')
        for z in range(lo[2],hi[2]+1):
            for y in range(lo[1],hi[1]+1):
                for x in range(lo[0],hi[0]+1):
                    i=index(x,y,z);q=[origin[0]+x*spacing,origin[1]+y*spacing,origin[2]+z*spacing];v=math.dist(p,q)-r
                    if v<2*spacing and v<field.get(i,2*spacing):field[i]=v
    cells=set()
    for i,v in field.items():
        if v>=0:continue
        outside[i]=2;z,rem=divmod(i,sz);y,x=divmod(rem,nx)
        for dx,dy,dz in product((-1,0),repeat=3):
            if 0<=x+dx<nx-1 and 0<=y+dy<ny-1 and 0<=z+dz<nz-1:cells.add(index(x+dx,y+dy,z+dz))
        if len(cells)>MAX_CELLS:stop('PRESENT_LIMIT','Mesh cell cap exceeded')
    progress.update(phase='exterior_flood',candidate_cells=len(cells))
    queue=array('I',[0]);outside[0]=1;head=0
    while head<len(queue):
        i=queue[head];head+=1;z,rem=divmod(i,sz);y,x=divmod(rem,nx)
        for valid,j in ((x>0,i-1),(x+1<nx,i+1),(y>0,i-sy),(y+1<ny,i+sy),(z>0,i-sz),(z+1<nz,i+sz)):
            if valid and outside[j]==0:outside[j]=1;queue.append(j)
    bin_size=max(r for p,r in spheres)+2*spacing;bins={}
    for n,(p,r) in enumerate(spheres):bins.setdefault(tuple(math.floor(x/bin_size) for x in p),[]).append(n)
    def nearby(p):
        key=tuple(math.floor(x/bin_size) for x in p)
        return [n for off in product((-1,0,1),repeat=3) for n in bins.get(tuple(a+b for a,b in zip(key,off)),())]
    def value(p,near):return min((math.dist(p,spheres[n][0])-spheres[n][1] for n in near),default=2*spacing)
    vertices=[];normals=[];faces=[];edges={}
    def edge(a,b):
        if a>b:a,b=b,a
        fa,fb=field.get(a,2*spacing),field.get(b,2*spacing)
        key=(a,a) if fa==0 else (b,b) if fb==0 else (a,b)
        progress['root_requests']+=1
        if key in edges:progress['root_cache_hits']+=1;return edges[key]
        pa,pb=point(a),point(b);near=sorted(set(nearby(pa)+nearby(pb)))
        if fa==0:q=pa
        elif fb==0:q=pb
        else:
            left,right=pa,pb;negative=fa<0
            for _ in range(20):
                q=mul(add(left,right),.5)
                if (value(q,near)<0)==negative:left=q
                else:right=q
            q=mul(add(left,right),.5)
        n=min(near,key=lambda n:math.dist(q,spheres[n][0])-spheres[n][1]);normal=unit(sub(q,spheres[n][0]))
        if normal is None:stop('PRESENT_GEOMETRY','Undefined exterior mesh normal')
        if len(vertices)>=MAX_VERTICES:stop('PRESENT_LIMIT','Exterior mesh vertex cap exceeded')
        i=len(vertices);vertices.append(q);normals.append(normal);edges[key]=i;progress['vertices_completed']=len(vertices);return i
    strides=(1,sy,sz);face_cache={}
    for base in sorted(cells):
        progress.update(phase='cube_contours',cell_base=base);segments=[]
        try:
            for fixed in range(3):
                u,v=[k for k in range(3) if k!=fixed]
                for side in (0,1):
                    a=base+side*strides[fixed];corners=(a,a+strides[u],a+strides[u]+strides[v],a+strides[v])
                    cached=face_cache.get(corners)
                    if cached is None:
                        cached,ambiguous=_face_contours(corners,[field.get(i,2*spacing) for i in corners])
                        if cached:face_cache[corners]=cached
                        progress['ambiguous_faces']+=int(ambiguous)
                    segments.extend(cached)
            for loop in _contour_loops(segments):
                exposed={outside[a if field.get(a,2*spacing)>=0 else b]==1 for a,b in loop}
                if exposed=={False}:continue  # Same original exterior-flood cavity exclusion.
                if exposed!={True}:stop('PRESENT_GEOMETRY','Contour mixes enclosed and exterior samples at this resolution')
                progress['contour_loops']+=1;progress['phase']='triangulation'
                ids=[edge(a,b) for a,b in loop]
                for triangle in _triangulate_loop(ids,vertices,normals):
                    if len(faces)>=max_faces:stop('PRESENT_LIMIT','Exterior mesh triangle cap exceeded')
                    faces.append(triangle);progress['triangles_completed']=len(faces)
            progress['cells_completed']+=1
        except EntryError as exc:
            if 'mesh' not in exc.evidence:exc.evidence=dict(exc.evidence,mesh=dict(progress))
            raise
    if not faces:stop('PRESENT_GEOMETRY','No supported exterior mesh; do not substitute atom dots')
    progress['phase']='topology_check'
    try:topology=_closed_topology(vertices,faces)
    except EntryError as exc:
        exc.evidence=dict(exc.evidence,mesh=dict(progress));raise
    progress.update(phase='complete',complete=True)
    return {'vertices':vertices,'normals':normals,'faces':faces,'method':'first-party exterior sphere-union field; shared grid-edge roots,canonical bilinear-saddle face contours,ear-clipped cell loops,20-step edge roots,6-neighbour exterior flood',
            'polygonization':{'version':'grid-edge-contours-1','ambiguous_face':'bilinear saddle; exact zero is nonnegative','interior':'each closed face-contour loop is a separate patch; no exact interior-topology claim','degeneracy':'refuse; no dropped nondegenerate faces or added centre/diagonal vertices'},
            'topology':topology,'statistics':progress,
            'spacing_angstrom':spacing,'radii_angstrom':dict(RADII),'opacity':.15,'grid_points':total,'field_evaluations_bound':work,'cells':len(cells),
            'bounds':[origin,[origin[k]+(dims[k]-1)*spacing for k in range(3)]],
            'limits':{'grid_points':max_points,'cells':MAX_CELLS,'vertices':MAX_VERTICES,'faces':max_faces},
            'claim':'Display VDW mesh only; resolution-dependent approximation, no solvent/energy/topology accuracy claim'}
