"""Optional text-only export of retained rigid poses; no molecular generation.

Use the existing checked bundle/pose readers. SDF remains chemistry authority.
Publication links a completed same-directory temporary inode, never a partial
target, and never replaces an existing destination.
"""
import json
import hashlib
import math
import os
from pathlib import Path
import re
import stat
import uuid

from aidd_docking.entry._io import EntryError, plain_path, recheck_binding, sha, loads
from aidd_docking.preparation._pdb_element import pdb_element
from ._inputs import checked_inputs

MAX_OUTPUT_BYTES=64*1024*1024
CHAINS='ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789'


def refuse(code,message):raise EntryError(code,message,stage='complex_export')


def _fixed(value,width,precision):
    if type(value) not in (int,float) or not math.isfinite(value):
        refuse('COMPLEX_PDB','Finite fixed-column numeric values required')
    text=f'{value:{width}.{precision}f}'
    if len(text)!=width:refuse('COMPLEX_PDB','Numeric value exceeds PDB column width')
    # Only generated ligand fields are normalized; receptor bytes stay intact.
    if float(text)==0:text=f'{0.:{width}.{precision}f}'
    return text


def _numeric(field,width,precision):
    if len(field)!=width or not re.fullmatch(r' *-?\d+\.\d{'+str(precision)+'}',field):
        refuse('COMPLEX_PDB','Nonrepresentable fixed-column receptor numeric field')
    value=float(field);_fixed(value,width,precision)
    return value


def _serial(field):
    if len(field)!=5 or not re.fullmatch(r' *\d+',field) or not 1<=int(field)<=99999:
        refuse('COMPLEX_PDB','Positive five-column PDB serial required')
    return int(field)


def _receptor(raw):
    try:lines=raw.decode('ascii').splitlines(keepends=True)
    except UnicodeError:refuse('COMPLEX_PDB','ASCII receptor PDB required')
    kept=[];serials=set();keys=set();chains=set();previous=None;bare_ter=0;omitted={};boundaries=[]
    for source_index,rawline in enumerate(lines):
        line=rawline.rstrip('\r\n');kind=line[:6].strip()
        if kind not in ('ATOM','HETATM','TER'):
            if kind:omitted[kind]=omitted.get(kind,0)+1
            continue
        if not rawline.endswith('\n') or len(line)>80 or any(ord(c)<32 or ord(c)>126 for c in line):
            refuse('COMPLEX_PDB','Receptor coordinate/TER lines require printable <=80 columns and a line ending')
        if kind=='TER':
            if previous is None or (kept and kept[-1].startswith(b'TER')):
                refuse('COMPLEX_PDB','Leading/repeated TER is ambiguous')
            sid=None
            if line.strip()=='TER':bare_ter+=1
            else:
                if len(line)<26 or line[:6]!='TER   ' or line[11:17]!=' '*6 or line[20]!=' ' or line[27:].strip():
                    refuse('COMPLEX_PDB','Malformed full TER columns')
                sid=_serial(line[6:11])
                if line.ljust(27)[17:27]!=previous[17:27]:refuse('COMPLEX_PDB','TER residue identity differs from preceding atom')
            boundaries.append({'block_index':len(kept),'source_line_index':source_index,
                'old_serial':sid,'new_serial':sid,
                'endpoint':{'chain':previous[21],'number':previous[22:26].strip(),
                            'insertion':previous[26].strip(),'resname':previous[17:20].strip()}})
            kept.append(rawline.encode('ascii'));continue
        if len(line)<78 or line[:6] not in ('ATOM  ','HETATM') or line[11]!=' ' or line[16]!=' ' or line[20]!=' ' or line[27:30]!=' '*3:
            refuse('COMPLEX_PDB','Receptor atom columns/blank resolved altloc required')
        sid=_serial(line[6:11])
        if sid in serials:refuse('COMPLEX_PDB','Duplicate receptor atom serial')
        serials.add(sid)
        name=line[12:16].strip();resname=line[17:20].strip();chain=line[21]
        if (not name or not re.fullmatch(r"[A-Za-z0-9'*+ -]{4}",line[12:16]) or
            not re.fullmatch('[A-Za-z0-9]{1,3}',resname) or chain not in CHAINS or
            not re.fullmatch(r' *-?\d+',line[22:26]) or line[26] not in ' '+CHAINS):
            refuse('COMPLEX_PDB','Unrepresentable receptor atom/residue identity')
        if len(f'{int(line[22:26]):4d}')!=4:refuse('COMPLEX_PDB','Residue number exceeds four columns')
        key=(chain,line[22:26].strip(),line[26],name)
        if kept and kept[-1].startswith(b'TER') and previous is not None and line[17:27]==previous[17:27]:
            refuse('COMPLEX_PDB','TER splits one source residue into ambiguous fragments')
        if key in keys:refuse('COMPLEX_PDB','Ambiguous duplicate receptor atom identity')
        keys.add(key);chains.add(chain)
        for a,b in ((30,38),(38,46),(46,54)):_numeric(line[a:b],8,3)
        occupancy=_numeric(line[54:60],6,2);_numeric(line[60:66],6,2)
        if not 0<=occupancy<=1:refuse('COMPLEX_PDB','Receptor occupancy outside retained0..1 range')
        try:pdb_element(line[76:78])
        except ValueError as exc:refuse('COMPLEX_PDB',str(exc))
        previous=line;kept.append(rawline.encode('ascii'))
    if not keys:refuse('COMPLEX_PDB','No receptor atoms')
    chain=next((c for c in CHAINS if c not in chains),None)
    if chain is None:refuse('COMPLEX_PDB','No unused PDB ligand chain')
    atom_max=max(serials);reserved=set(serials)
    # Reserve valid unique TER IDs first; remapping never steals a later valid ID.
    for boundary in boundaries:
        sid=boundary['old_serial']
        if sid is None:boundary['reason']='retained_bare_boundary'
        elif sid in reserved:
            boundary['reason']='atom_serial_collision' if sid in serials else 'duplicate_TER_serial'
        else:reserved.add(sid);boundary['reason']='retained_unique'
    def free_serial():
        candidate=max(reserved)+1
        if candidate>99999:candidate=next((n for n in range(1,100000) if n not in reserved),None)
        if candidate is None:refuse('COMPLEX_PDB','No representable free TER serial')
        reserved.add(candidate);return candidate
    for boundary in boundaries:
        if boundary['reason'] in ('atom_serial_collision','duplicate_TER_serial'):
            sid=free_serial();boundary['new_serial']=sid;i=boundary['block_index']
            line=kept[i];kept[i]=line[:6]+f'{sid:5d}'.encode()+line[11:]
    if not kept[-1].startswith(b'TER'):
        sid=free_serial()
        boundaries.append({'block_index':len(kept),'source_line_index':None,'old_serial':None,'new_serial':sid,
            'endpoint':{'chain':previous[21],'number':previous[22:26].strip(),
                        'insertion':previous[26].strip(),'resname':previous[17:20].strip()},
            'reason':'missing_terminal_separator'})
        kept.append((f'TER   {sid:5d}      '+previous[17:27]+'\n').encode('ascii'))
    return kept,chain,atom_max,reserved,bare_ter,omitted,boundaries


def _first_ligand_serial(atom_max,reserved,count):
    first=atom_max+1
    while first+count-1<=99999:
        clashes=[n for n in range(first,first+count) if n in reserved]
        if not clashes:return first
        first=max(clashes)+1
    refuse('COMPLEX_PDB','No free representable contiguous ligand serial range after receptor atoms')


def _ligand_layout(pose,chain,first):
    if not 1<=first<=99999 or first+len(pose['atoms'])-1>99999:
        refuse('COMPLEX_PDB','Ligand serial range exceeds PDB capacity')
    mapping={m['authoritative_index']:m['pdbqt_serial'] for m in pose['mapping']}
    if set(mapping)!=set(range(len(pose['atoms']))):refuse('COMPLEX_MAPPING','Complete authoritative mapping required')
    names={};layout=[]
    for index,a in enumerate(pose['atoms']):
        if type(a['index']) is not int or a['index']!=index:refuse('COMPLEX_MAPPING','Ordered authoritative indices required')
        element=a['element']
        if type(element) is not str or len(element)>2:refuse('COMPLEX_PDB','Unrepresentable ligand element')
        try:
            if pdb_element(f'{element:>2s}')!=element:refuse('COMPLEX_PDB','Canonical ligand element required')
        except ValueError as exc:refuse('COMPLEX_PDB',str(exc))
        names[element]=names.get(element,0)+1;name=element+str(names[element])
        if len(name)>4:refuse('COMPLEX_PDB','Ligand atom name exceeds four columns')
        layout.append({'authoritative_index':index,'serial':first+index,'name':name,'element':element,
                       'chain':chain,'resname':'LIG','resseq':1,'pdbqt_serial':mapping[index]})
    return layout


def _ligand_lines(pose,layout):
    result=[]
    for a,m in zip(pose['atoms'],layout):
        xyz=a['xyz']
        if type(xyz) not in (list,tuple) or len(xyz)!=3:refuse('COMPLEX_PDB','Ligand coordinate triple required')
        fields=''.join(_fixed(v,8,3) for v in xyz)
        result.append((f'HETATM{m["serial"]:5d} {m["name"]:>4s} LIG {m["chain"]}   1    '+fields+
                       f'  1.00  0.00          {m["element"]:>2s}  \n').encode('ascii'))
    return result


def _connectivity(bonds,layout):
    neighbors={i:set() for i in range(len(layout))};seen=set()
    for bond in bonds:
        a,b=bond['a'],bond['b']
        if type(a) is not int or type(b) is not int or a==b or a not in neighbors or b not in neighbors:
            refuse('COMPLEX_MAPPING','Invalid ligand connectivity index')
        key=tuple(sorted((a,b)))
        if key in seen:refuse('COMPLEX_MAPPING','Duplicate ligand bond')
        seen.add(key);neighbors[a].add(b);neighbors[b].add(a)
    lines=[]
    for a,targets in neighbors.items():
        ordered=sorted(layout[b]['serial'] for b in targets)
        for start in range(0,len(ordered),4):
            lines.append(('CONECT'+f'{layout[a]["serial"]:5d}'+''.join(f'{b:5d}' for b in ordered[start:start+4])+'\n').encode('ascii'))
    return lines


def _counts(pose):
    result={'total':len(pose['atoms']),'mapped_heavy':0,'mapped_polar_h':0,
            'mapped_nonpolar_h':0,'unmapped_merged_nonpolar_h':0}
    neighbors={i:[] for i in range(len(pose['atoms']))}
    for b in pose['bonds']:neighbors[b['a']].append(b['b']);neighbors[b['b']].append(b['a'])
    for row in pose['mapping']:
        i=row['authoritative_index'];atom=pose['atoms'][i]
        if atom['element']!='H':result['mapped_heavy']+=1;continue
        parents=neighbors[i]
        if len(parents)!=1:refuse('COMPLEX_MAPPING','Retained H must have one authoritative parent')
        parent=pose['atoms'][parents[0]]['element']
        if parent=='H':refuse('COMPLEX_MAPPING','H count classification requires a heavy-atom parent')
        carbon=parent=='C'
        if row['pdbqt_serial'] is None:
            if not carbon:refuse('COMPLEX_MAPPING','Unmapped H is not retained merged carbon-bound H')
            result['unmapped_merged_nonpolar_h']+=1
        else:result['mapped_nonpolar_h' if carbon else 'mapped_polar_h']+=1
    return result


def _remark(number,text):
    # Escape identifiers/warnings before this helper. Wrapping never truncates.
    prefix=f'REMARK {number:3d} '
    width=80-len(prefix)
    return [(prefix+text[i:i+width]+'\n').encode('ascii') for i in range(0,len(text),width)]


def _build(source):
    receptor,chain,atom_max,reserved,bare,omitted,boundaries=_receptor(source['raw']['receptor'])
    poses=source['poses'];first=_first_ligand_serial(atom_max,reserved,len(poses[0]['atoms']))
    layout=_ligand_layout(poses[0],chain,first)
    conect=_connectivity(poses[0]['bonds'],layout);counts=_counts(poses[0]);models=[]
    header=[]
    for key,value in {'schema':'aidd-complexes-pdb-v1','case_id':source['provenance']['case_id'],
        'job_id':source['provenance']['job_id'],'pose_count':len(poses),
        'receptor_sha256':sha(source['raw']['receptor']),'poses.sdf_sha256':sha(source['raw']['poses.sdf']),
        'scores.csv_sha256':sha(source['raw']['scores.csv']),
        'ligand':{'chain':chain,'resname':'LIG','resseq':1,'serial_range':[first,first+len(layout)-1]},
        'ligand_atom_counts':counts,'TER_display_audit':boundaries}.items():
        header+=_remark(1,key+' '+json.dumps(value,ensure_ascii=True,allow_nan=False,separators=(',',':')))
    for text in ('poses.sdf is authoritative for ligand graph, bond orders, charge, isotopes and stereo.',
                 'Rigid docking pose series, NOT an MD trajectory; ligand occupancy1.00 is a format placeholder.',
                 'Mapped atoms follow poses.pdbqt; merged nonpolar H coordinates come from poses.sdf.',
                 'Receptor atom bytes are unchanged; display-only TER serial changes are audited.',
                 'Failed/unassessed checks and receptor uncertainty are retained in the export receipt.'):
        header+=_remark(1,text)
    if source.get('projection'):
        header += _remark(1, source['projection']['note'])
    for rank,p in enumerate(poses,1):
        if p['rank']!=rank or not math.isfinite(p['score']):refuse('COMPLEX_MAPPING','Ordered finite ranks/scores required')
        row={'model':rank,'rank':rank,'pose_id':p['id'],'score_kcal_mol':p['score'],'pose_status':p['qc']['status']}
        models.append(row)
        header+=_remark(2,f'MODEL {rank} RANK {rank} POSE_ID '+json.dumps(p['id'],ensure_ascii=True))
        header+=_remark(2,f'MODEL {rank} VINA_KCAL_MOL {p["score"]!r} STATUS '+json.dumps(row['pose_status'],ensure_ascii=True))
    chunks=list(header);size=sum(map(len,chunks))
    for rank,p in enumerate(poses,1):
        if (_ligand_layout(p,chain,first)!=layout or _connectivity(p['bonds'],layout)!=conect or _counts(p)!=counts):
            refuse('COMPLEX_MAPPING','Pose topology/identity/H mapping changed across states')
        block=[f'MODEL     {rank:4d}\n'.encode(),*receptor,*_ligand_lines(p,layout),b'ENDMDL\n']
        size+=sum(map(len,block))
        if size>MAX_OUTPUT_BYTES:refuse('COMPLEX_LIMIT','Complex series exceeds64 MiB')
        chunks+=block
    chunks+=conect+[b'END\n'];data=b''.join(chunks)
    if len(data)>MAX_OUTPUT_BYTES:refuse('COMPLEX_LIMIT','Complex series exceeds64 MiB')
    _self_check(data,source,receptor,layout,conect,header)
    return data,{'ligand_chain':chain,'ligand_resname':'LIG','ligand_resseq':1,
        'ligand_serial_range':[first,first+len(layout)-1],'ligand_atom_map':layout,
        'ligand_atom_counts':counts,'models':models,'receptor_atom_count':len(source['atoms']),
        'receptor_occupancy_counts':{
            'zero':sum(a['occupancy']==0 for a in source['atoms']),
            'fractional':sum(0<a['occupancy']<1 for a in source['atoms']),
            'one':sum(a['occupancy']==1 for a in source['atoms'])},
        'receptor_bare_TER_count':bare,'receptor_annotation_records_not_copied':omitted,
        'ter_display_audit':boundaries}


def _self_check(data,source,receptor,layout,conect,header):
    """Check actual serialized fields and same-rank XYZ before publication."""
    if any(len(line)>80 for line in data.splitlines()):refuse('COMPLEX_SERIALIZATION','Serialized record exceeds80 columns')
    lines=data.splitlines(keepends=True);cursor=len(header)
    from aidd_docking.preparation.meeko_adapter import parse_pdbqt
    blocks=re.findall(rb'(?m)^MODEL\s+(\d+)\s*\n(.*?)^ENDMDL\s*$',source['raw']['poses.pdbqt'],re.S|re.M)
    if len(blocks)!=len(source['poses']):refuse('COMPLEX_SERIALIZATION','Mapped PDBQT state count changed')
    if lines[:cursor]!=header:refuse('COMPLEX_SERIALIZATION','Header changed during serialization')
    for rank,p in enumerate(source['poses'],1):
        qt=parse_pdbqt(blocks[rank-1][1].decode('ascii'),ligand=True)
        if lines[cursor]!=f'MODEL     {rank:4d}\n'.encode():refuse('COMPLEX_SERIALIZATION','MODEL framing differs')
        cursor+=1
        if lines[cursor:cursor+len(receptor)]!=receptor:refuse('COMPLEX_SERIALIZATION','Receptor differs between states')
        cursor+=len(receptor)
        for a,m in zip(p['atoms'],layout):
            line=lines[cursor].decode('ascii');cursor+=1
            if (line[:6]!='HETATM' or int(line[6:11])!=m['serial'] or line[12:16].strip()!=m['name'] or
                line[17:27]!=f'LIG {m["chain"]}   1 ' or line[16]!=' ' or line[76:78].strip()!=m['element'] or
                line[54:66]!='  1.00  0.00' or len(line.rstrip('\n'))!=80):
                refuse('COMPLEX_SERIALIZATION','Ligand PDB columns/identity changed')
            actual=[float(line[x:y]) for x,y in ((30,38),(38,46),(46,54))]
            if any(not math.isfinite(v) for v in actual) or max(abs(x-y) for x,y in zip(actual,a['xyz']))>0.001+1e-9:
                refuse('COMPLEX_SERIALIZATION','Serialized ligand is not the same retained rank/coordinate frame')
            if m['pdbqt_serial'] is not None and max(abs(x-y) for x,y in zip(actual,qt[m['pdbqt_serial']].xyz))>0.001+1e-9:
                refuse('COMPLEX_SERIALIZATION','Serialized mapped atom differs from same-rank PDBQT beyond0.001 A')
        if lines[cursor]!=b'ENDMDL\n':refuse('COMPLEX_SERIALIZATION','ENDMDL framing differs')
        cursor+=1
    if lines[cursor:]!=conect+[b'END\n']:refuse('COMPLEX_SERIALIZATION','Connectivity must occur once after final model')


def _publish(output,data,records):
    parent=output.parent
    if not parent.is_dir() or output.exists():refuse('COMPLEX_OUTPUT','Existing parent and fresh output file required')
    dfd=os.open(parent,os.O_RDONLY|os.O_DIRECTORY|os.O_NOFOLLOW)
    temporary='.aidd-complexes-'+uuid.uuid4().hex+'.tmp';fd=None;identity=None;linked=False
    def same_parent():
        current=plain_path(str(parent),Path.cwd());info=os.stat(current,follow_symlinks=False);held=os.fstat(dfd)
        if (info.st_dev,info.st_ino)!=(held.st_dev,held.st_ino):refuse('COMPLEX_OUTPUT','Output parent changed')
    def remove_owned(name):
        try:info=os.stat(name,dir_fd=dfd,follow_symlinks=False)
        except FileNotFoundError:return
        if identity!=(info.st_dev,info.st_ino):raise OSError('Owned publication inode changed: '+name)
        os.unlink(name,dir_fd=dfd)
    def check_file(name,links):
        info=os.stat(name,dir_fd=dfd,follow_symlinks=False)
        if (identity!=(info.st_dev,info.st_ino) or not stat.S_ISREG(info.st_mode) or
            info.st_size!=len(data) or info.st_nlink!=links):
            refuse('COMPLEX_OUTPUT','Completed publication inode/type/size changed')
        h=hashlib.sha256();offset=0
        while offset<len(data):
            chunk=os.pread(fd,min(65536,len(data)-offset),offset)
            if not chunk:refuse('COMPLEX_OUTPUT','Completed publication bytes became incomplete')
            h.update(chunk);offset+=len(chunk)
        if h.hexdigest()!=sha(data):refuse('COMPLEX_OUTPUT','Completed publication bytes changed')
    try:
        same_parent()
        fd=os.open(temporary,os.O_RDWR|os.O_CREAT|os.O_EXCL|os.O_NOFOLLOW,0o600,dir_fd=dfd)
        info=os.fstat(fd);identity=(info.st_dev,info.st_ino)
        if not stat.S_ISREG(info.st_mode) or info.st_nlink!=1:refuse('COMPLEX_OUTPUT','Unexpected temporary inode')
        view=memoryview(data)
        while view:
            count=os.write(fd,view[:65536])
            if count<=0:raise OSError('Zero-length temporary write')
            view=view[count:]
        os.fsync(fd);check_file(temporary,1)
        for item in records.values():recheck_binding(item)
        same_parent()
        os.link(temporary,output.name,src_dir_fd=dfd,dst_dir_fd=dfd,follow_symlinks=False)
        linked=True
        check_file(output.name,2)
        for item in records.values():recheck_binding(item)
        same_parent();remove_owned(temporary);os.fsync(dfd)
        os.close(fd);fd=None
    except BaseException as exc:
        cleanup=[]
        if fd is not None:
            try:os.close(fd)
            except OSError as error:cleanup.append(str(error))
        for name in ([output.name] if linked else [])+[temporary]:
            try:remove_owned(name)
            except OSError as error:cleanup.append(str(error))
        if cleanup:
            raise EntryError('COMPLEX_CLEANUP','Publication refused; owned-file cleanup needs attention',
                stage='complex_export',evidence={'cleanup_errors':cleanup,'output':str(output)}) from exc
        if isinstance(exc,EntryError):raise
        if not isinstance(exc,Exception):raise
        raise EntryError('COMPLEX_OUTPUT','Exclusive atomic publication failed: '+str(exc),stage='complex_export') from exc
    finally:os.close(dfd)


def export_complexes(bundle,receptor,output,*,preparation_manifest=None):
    """Export all retained ranks to one fresh PDB; never prepare/dock/render."""
    try:
        source=checked_inputs(bundle,receptor,preparation_manifest)
        destination=plain_path(str(output),Path.cwd())
        if destination==source['root'] or destination.is_relative_to(source['root']):
            refuse('COMPLEX_OUTPUT','Export outside the immutable seven-file results directory')
        if destination.exists() or any(destination==Path(r['path']) for r in source['records'].values()):
            refuse('COMPLEX_OUTPUT','Output exists or aliases a retained input')
        data,details=_build(source)
        from aidd_docking import __version__
        states={}
        for row in details['models']:states[row['pose_status']]=states.get(row['pose_status'],0)+1
        warnings={'input_limitations':source['provenance'].get('input_limitations'),
            'provenance_warnings':source['provenance'].get('warnings'),
            'preparation_warnings':source['manifest'].get('warnings'),
            'receptor_unobserved_model':source['manifest'].get('unobserved_model'),
            'qc_warnings':source['qc'].get('warnings'),
            'failure_records':loads(source['raw']['failures.json']),
            'per_pose':[{'rank':p['rank'],'qc':p['qc']} for p in source['poses']]}
        receipt={'schema_id':'aidd-complexes-export-v1','status':'exported','command':'export-complexes',
            'version':__version__,'output':str(destination),'output_sha256':sha(data),'output_size_bytes':len(data),
            'case_id':source['provenance']['case_id'],'job_id':source['provenance']['job_id'],
            'pose_count':len(source['poses']),'state_counts':states,**details,
            'source_bindings':source['records'],'retained_warnings':warnings,
            'hydrogen_count_semantics':'mapped_polar_h is retained H on a non-carbon heavy parent; not donor geometry or interaction assessment',
            'authority':'poses.sdf for graph/bond orders/charge/isotopes/stereo; PDB is a rigid pose-series view, not MD',
            'limitations':['No preparation, docking, alignment, optimization or interaction recomputation',
                'Ligand occupancy1.00 is a format placeholder; receptor occupancy is retained source data',
                'Mapped heavy/H coordinates follow same-rank PDBQT; merged carbon-bound H come from SDF',
                'PDB CONECT records are symmetric ligand-only adjacency, not portable bond orders',
                'Viewers may infer extra proximity bonds; this file asserts no protein-ligand CONECT edges',
                'Exported states retain failed/unassessed QC and unobserved receptor uncertainty; export is not scientific acceptance']}
        if source.get('projection'):
            receipt['receptor_projection'] = source['projection']
        # JSON serialization must succeed BEFORE any publication side effect.
        json.dumps(receipt,allow_nan=False,ensure_ascii=True)
        _publish(destination,data,source['records'])
        return receipt
    except EntryError:raise
    except (ValueError,TypeError,KeyError,IndexError,UnicodeError,OverflowError) as exc:
        raise EntryError('COMPLEX_INPUT','Malformed retained export data: '+str(exc)[:512],stage='complex_export') from exc
    except OSError as exc:
        raise EntryError('COMPLEX_IO','Cannot read/export retained files: '+str(exc)[:512],stage='complex_export') from exc
