"""Provisional local heavy-atom repair geometry, not a force field or rotamer search.

Only terms involving an addition are assessed. Observed atoms are never optimized.
Connectivity/stereocenter authority is the existing frozen named topology.
"""
import math
from itertools import combinations

from ._model_topology import TOPOLOGY
from .contracts import PreparationError, digest

METHOD = 'added-heavy-geometry-v1'
BOUNDS = {'bond_angstrom':[1.10,1.95], 'terminal_CO_angstrom':[1.15,1.40],
          'declared_disulfide_angstrom':[1.5,2.5],
          'angle_degrees':[85.,145.], 'terminal_angle_degrees':[100.,140.],
          'terminal_plane_degrees':20., 'intra_nonbonded_angstrom':1.80,
          'inter_nonbonded_angstrom':1.50, 'stereo_volume_angstrom3':.05,
          'oxt_bond_angstrom':1.255, 'chi_steps':12, 'max_pair_work':5000000,
          'clearance_arithmetic_tie_angstrom':1e-9}


def fail(message):
    raise PreparationError('REPAIR_NEW_GEOMETRY',message,stage='receptor_repair')


def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def unit(v):
    length=math.sqrt(dot(v,v))
    if length<1e-6:fail('Degenerate observed/template local frame')
    return tuple(x/length for x in v)


def angle(a,b,c):
    x,y=sub(a,b),sub(c,b);length=math.sqrt(dot(x,x)*dot(y,y))
    return None if length<1e-12 else math.degrees(math.acos(max(-1.,min(1.,dot(x,y)/length))))


def oxt_position(coords):
    """Exterior bisector of observed CA-C-O, in Angstrom; no observed movement."""
    try:ca,c,o=(coords[n] for n in ('CA','C','O'))
    except KeyError:fail('Planned OXT requires observed CA, C and O')
    a,b=unit(sub(ca,c)),unit(sub(o,c))
    # Both parallel and antiparallel anchors lack a trustworthy carbonyl plane.
    if math.sqrt(dot(cross(a,b),cross(a,b)))<1e-6:
        fail('Planned OXT has collinear CA-C-O anchors')
    direction=unit(tuple(x+y for x,y in zip(a,b)))
    return tuple(x-BOUNDS['oxt_bond_angstrom']*y for x,y in zip(c,direction))


def graph(atoms,plan):
    adjacency={k:set() for k in atoms}
    residues={k[0]:a['resname'] for k,a in atoms.items()}
    def connect(a,b):
        if a in atoms and b in atoms:
            adjacency[a].add(b);adjacency[b].add(a)
    for r,name in residues.items():
        if name not in TOPOLOGY['residues']:fail('No frozen heavy topology for '+r)
        for a,b in TOPOLOGY['residues'][name]['bonds']:connect((r,a),(r,b))
        connect((r,'C'),(r,'OXT'))
    for segment in plan['segments']:
        for a,b in zip(segment,segment[1:]):connect((a,'C'),(b,'N'))
    for a,b in plan['target_state']['disulfides']:connect((a,'SG'),(b,'SG'))
    return adjacency


class Work:
    def __init__(self):self.pairs=0
    def pair(self):
        self.pairs+=1
        if self.pairs>BOUNDS['max_pair_work']:fail('Local repair pair-work budget exceeded; no retry')


def violations(atoms,added,plan,*,work=None):
    """Return bounded actionable failures; direct covalent neighbors are excluded.

    Includes every ring closure, all local angles, and stereo terms touched by an
    addition. Inter-residue 1.91 A polar contacts are not severe-overlap failures.
    """
    work=work or Work();adj=graph(atoms,plan);flags=[]
    def flag(kind,keys,**values):
        if len(flags)<128:flags.append({'kind':kind,'atoms':[list(k) for k in keys],**values})
    for k in sorted(added):
        if k not in atoms:fail('Missing planned addition '+repr(k))
        for other in sorted(adj[k]):
            if other in added and other<k:continue
            distance=math.dist(atoms[k]['xyz'],atoms[other]['xyz'])
            bounds=BOUNDS['terminal_CO_angstrom'] if k[1]=='OXT' or other[1]=='OXT' else BOUNDS['bond_angstrom']
            if k[1]==other[1]=='SG' and k[0]!=other[0]:bounds=BOUNDS['declared_disulfide_angstrom']
            if not bounds[0]-1e-9<=distance<=bounds[1]+1e-9:flag('bond', (k,other),angstrom=distance)
    for center in sorted(adj):
        for left,right in combinations(sorted(adj[center]),2):
            if not added.intersection((left,center,right)):continue
            terminal=(center[1]=='C' and left[0]==center[0]==right[0] and {left[1],right[1]} in ({'CA','OXT'},{'O','OXT'}))
            bounds=BOUNDS['terminal_angle_degrees'] if terminal else BOUNDS['angle_degrees']
            value=angle(atoms[left]['xyz'],atoms[center]['xyz'],atoms[right]['xyz'])
            if value is None or not bounds[0]-1e-9<=value<=bounds[1]+1e-9:
                flag('angle',(left,center,right),degrees=value)
    for r in sorted({k[0] for k in added}):
        keys=[(r,n) for n in ('CA','C','O','OXT')]
        if (r,'OXT') in added and all(k in atoms for k in keys):
            ca,c,o,x=(atoms[k]['xyz'] for k in keys)
            normal=cross(sub(ca,c),sub(o,c));v=sub(x,c)
            denom=math.sqrt(dot(normal,normal)*dot(v,v))
            value=None if denom<1e-12 else math.degrees(math.asin(min(1.,abs(dot(normal,v))/denom)))
            if value is None or value>BOUNDS['terminal_plane_degrees']+1e-9:flag('terminal_plane',keys,degrees=value)
        name=next(a['resname'] for k,a in atoms.items() if k[0]==r)
        authority=TOPOLOGY['residues'][name]
        centers=[]
        if name!='GLY':centers.append(('CA',('N','C','CB'),authority['alpha_template']))
        if name in ('ILE','THR'):
            centers.append(('CB',('CA','CG1','CG2') if name=='ILE' else ('CA','OG1','CG2'),authority['beta_template']))
        for center,names,template in centers:
            keys=[(r,center),*((r,n) for n in names)]
            if not added.intersection(keys) or not all(k in atoms for k in keys):continue
            vectors=[sub(atoms[(r,n)]['xyz'],atoms[(r,center)]['xyz']) for n in names]
            reference=[sub(template[n],template[center]) for n in names]
            value=dot(vectors[0],cross(vectors[1],vectors[2]));expected=dot(reference[0],cross(reference[1],reference[2]))
            if abs(value)<BOUNDS['stereo_volume_angstrom3'] or value*expected<=0:
                flag('chirality_or_degeneracy',keys,signed_volume_angstrom3=value)
    for k in sorted(added):
        for other in sorted(atoms):
            if k==other or (other in added and other<k) or other in adj[k] or atoms[other]['element']=='H':continue
            pair=tuple(sorted((k,other)));work.pair()
            minimum=BOUNDS['intra_nonbonded_angstrom'] if k[0]==other[0] else BOUNDS['inter_nonbonded_angstrom']
            distance=math.dist(atoms[k]['xyz'],atoms[other]['xyz'])
            if distance<minimum-1e-9:flag('nonbonded',pair,angstrom=distance,minimum_angstrom=minimum)
    return flags


def require_geometry(atoms,added,plan):
    flags=violations(atoms,added,plan)
    if flags:fail('Added heavy-atom geometry failed: '+repr(flags[:8]))


def frame(coords,g,p,a):
    e1=unit(sub(coords[a],coords[p]));v=sub(coords[g],coords[p])
    e2=unit(tuple(x-dot(v,e1)*y for x,y in zip(v,e1)))
    return e1,e2,cross(e1,e2)


def recover(atoms,added,plan,resid,template,*,work=None):
    """One connected missing subgraph, one attachment, observed G/P/A frame.

    Cyclic subgraphs (an incomplete ring tail) are supported; missing internal
    bridges, multiple attachments or backbone atoms are not. Exactly12 rotations,
    no retries/observed movement. Only acceptable candidates compete on clearance.
    """
    if (type(template) is not dict or any(type(n) is not str or type(v) not in (list,tuple) or len(v)!=3 or
        any(type(x) not in (int,float) or not math.isfinite(x) for x in v) for n,v in template.items())):
        fail('Loaded template coordinates must be finite named heavy-atom triples')
    work=work or Work();missing={k for k in added if k[0]==resid and k[1]!='OXT'}
    if not missing or any(k[1] in ('N','CA','C','O') for k in missing):fail('Recovery needs a missing side-chain subgraph')
    adj=graph(atoms,plan);visited=set();todo=[min(missing)]
    while todo:
        k=todo.pop()
        if k in visited:continue
        visited.add(k);todo.extend(adj[k]&missing-visited)
    # A ring tail can have two edges to the SAME observed attachment atom.
    # Missing internal bridges instead touch multiple observed atoms and refuse.
    attachments={o for m in missing for o in adj[m] if o not in missing}
    if visited!=missing or len(attachments)!=1:fail('Recovery requires one connected missing subgraph with one observed attachment: '+resid)
    a=next(iter(attachments));observed={k for k in atoms if k[0]==resid and k not in added}
    # Prefer a frame along the observed backbone-to-sidechain path; no target hints.
    candidates=[(g,p) for p in sorted(adj[a]&observed) for g in sorted(adj[p]&observed) if g!=a]
    if not candidates:fail('No observed G/P/A anchor frame for '+resid)
    coords={k[1]:v['xyz'] for k,v in atoms.items() if k[0]==resid}
    anchor=None
    for g,p in candidates:
        names=(g[1],p[1],a[1])
        if not all(n in template for n in (*names,*(k[1] for k in missing))):continue
        try:source_frame=frame(template,*names);target_frame=frame(coords,*names)
        except PreparationError:continue
        anchor=(names,source_frame,target_frame);break
    if anchor is None:fail('No nondegenerate observed/template frame for '+resid)
    names,sf,tf=anchor;base={}
    for k in sorted(missing):
        v=sub(template[k[1]],template[a[1]])
        components=[dot(v,e) for e in sf]
        base[k]=tuple(sum(v*e[i] for v,e in zip(components,tf)) for i in range(3))
    records=[];best=None
    for index in range(BOUNDS['chi_steps']):
        radians=math.radians(index*30);c,s=math.cos(radians),math.sin(radians);trial=dict(atoms)
        for k,v in base.items():
            axis=tf[0];rot=tuple(c*x+s*y+(1-c)*dot(axis,v)*z for x,y,z in zip(v,cross(axis,v),axis))
            trial[k]=dict(atoms[k],xyz=tuple(x+y for x,y in zip(coords[a[1]],rot)))
        flags=violations(trial,missing,plan,work=work)
        clearance=None
        if not flags:
            for k in sorted(missing):
                for other in sorted(trial):
                    if k==other or other in adj[k] or trial[other]['element']=='H':continue
                    work.pair();d=math.dist(trial[k]['xyz'],trial[other]['xyz'])
                    clearance=d if clearance is None else min(clearance,d)
        records.append({'index':index,'accepted':not flags,'minimum_clearance_angstrom':clearance,'violations':flags})
        if not flags and (best is None or clearance>best[0]+BOUNDS['clearance_arithmetic_tie_angstrom']):
            best=(clearance,index,trial)
    if best is None:fail('No acceptable12-angle local recovery for '+resid+': '+repr(records[:2]))
    _,index,result=best
    return result,{'residue':resid,'anchors':list(names),'added_atoms':sorted(k[1] for k in missing),
                   'template_coordinates_sha256':digest({n:list(v) for n,v in sorted(template.items())}),
                   'selected_index':index,'candidates':records}
