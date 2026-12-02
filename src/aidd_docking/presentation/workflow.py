"""One opt-in publisher for an offline result presentation, never a pipeline."""
from __future__ import annotations
import base64
from collections import defaultdict
from importlib.resources import files
import json
import hashlib
import platform
from importlib import metadata
import os
from pathlib import Path
import shutil
import tempfile
from aidd_docking.entry._io import encode, plain_path, recheck_binding, sha
from ._inputs import checked_inputs, refuse
from ._review import adapt_pose

VERSION='1.0.0'
RENDERER_VERSION='1.0.1'
MAX_OUTPUT_BYTES=64*1024*1024
MAX_HTML_BYTES=16*1024*1024


def _complex(source, pose):
    """Viewing PDB only: exact receptor lines, unchanged retained ligand XYZ."""
    lines=source['raw']['receptor'].decode('ascii').splitlines()
    atoms=source['atoms']; used={r['chain'] for r in source['residues'].values()}
    chain=next((x for x in 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789' if x not in used),None)
    if chain is None:refuse('PRESENT_PDB','No free PDB chain for viewing ligand; no chain collision allowed')
    serial=max(a['serial'] for a in atoms); count=len(pose['atoms'])
    if serial<1 or serial+count>99999:refuse('PRESENT_PDB','PDB atom serial limit; no renumbering receptor')
    keep=[l for l in lines if not l.startswith(('END','MASTER','MODEL'))]
    if source.get('projection'):
        from ._complexes import _remark
        keep[:0] = [line.decode('ascii').rstrip() for line in _remark(1, source['projection']['note'])]
    keep+=['TER']
    amap=[]; names=defaultdict(int)
    for a,m in zip(pose['atoms'],sorted(pose['mapping'],key=lambda x:x['authoritative_index'])):
        element=a['element'];names[element]+=1;name=element+str(names[element]);sid=serial+a['index']+1;x,y,z=a['xyz']
        if len(name)>4 or any(len(f'{v:8.3f}')!=8 for v in (x,y,z)):refuse('PRESENT_PDB','Coordinate/atom name exceeds PDB viewing format')
        keep.append(f'HETATM{sid:5d} {name:>4s} LIG {chain}   1    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {element:>2s}  ')
        amap.append({'authoritative_index':a['index'],'pdbqt_serial':m['pdbqt_serial'],'view_pdb_serial':sid,'view_chain':chain,'view_residue':1,'view_atom_name':name,'xyz':a['xyz']})
    for b in pose['bonds']:keep.append(f'CONECT{serial+b["a"]+1:5d}{serial+b["b"]+1:5d}')
    keep.append('END')
    return ('\n'.join(keep)+'\n').encode(),amap


def _html(data):
    assets=files('aidd_docking.presentation').joinpath('assets')
    script=assets.joinpath('viewer.js').read_bytes();style=assets.joinpath('style.css').read_bytes();license_data=assets.joinpath('LICENSE').read_bytes()
    def csp_hash(b):return 'sha256-'+base64.b64encode(hashlib.sha256(b).digest()).decode()
    payload=json.dumps(data,ensure_ascii=True,allow_nan=False,separators=(',',':')).replace('<','\\u003c').replace('>','\\u003e').replace('&','\\u0026')
    # All dynamic DOM content is textContent. The payload is inert JSON, never JS.
    html='''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; img-src data:; connect-src 'none'; object-src 'none'; base-uri 'none'; form-action 'none'; script-src %s; style-src %s">
<title>Docking model presentation</title><style>%s</style></head><body>
<header><h1>Docking models · offline view</h1><p id="case"></p><p>Scores are predictions, not measured affinity. Interactions are model observations, not biological importance.</p></header>
<main><section class="spatial"><div class="toolbar"><label>Pose <select id="pose"></select></label><button id="reset">Reset view</button><label><input id="contacts" type="checkbox" checked> Interaction lines</label></div>
<canvas id="view" width="1000" height="720" tabindex="0" aria-label="3D receptor pocket and ligand; drag to rotate, wheel or plus/minus to zoom, arrow keys to rotate"></canvas>
<p>Drag to rotate · wheel / + − to zoom · arrows to rotate · Reset restores camera. Full residues within6 Å of any retained ligand pose plus all interaction-event residues are shown; display crop is not a physical cutoff. Grey protein atoms, colored ligand. Lines within ligand are retained graph bonds; dashed interaction lines are labeled facts.</p><p id="spatial-status"></p></section>
<aside><h2 id="pose-title"></h2><dl id="summary"></dl><h3>Retained QC and warnings</h3><div id="qc-summary"></div><details><summary>Original retained QC details</summary><pre id="qc"></pre></details><h3>Retained receptor uncertainty</h3><div id="uncertainty" class="retained-panel"></div><details><summary>Raw retained pose uncertainty</summary><pre id="uncertainty-raw"></pre></details><h3>Retained warnings</h3><div id="warnings" class="retained-panel" role="note"></div><details><summary>Raw retained warnings</summary><pre id="warnings-raw"></pre></details><h3>Interaction evidence</h3><div id="interaction-status" class="retained-panel"></div><details><summary>Raw retained interaction evidence</summary><pre id="interaction-raw"></pre></details><div id="events"></div><details><summary>Selected interaction: exact original mapped geometry</summary><pre id="event-detail">Select an interaction row for exact mapped geometry.</pre></details></aside>
<section class="wide"><h2>Retained scores / RMSD</h2><p id="plot-label"></p><svg id="plot" viewBox="0 0 900 250" role="img"></svg><div id="scores"></div></section>
<section class="wide"><h2>Per-pose residue/type occurrence</h2><p>One occurrence per pose/residue/type, regardless of atom-pair count. Empty is meaningful only for assessed types. NA means unavailable. Frequencies are not probabilities.</p><div id="heatmap"></div></section>
<section class="wide"><h2>Limits and provenance</h2><div id="limits" class="retained-panel"></div><p>Stored warnings are listed in the warnings panel above.</p><details><summary>Raw retained limits and provenance fields</summary><pre id="limits-raw"></pre></details><p>Retained source files, review bundles, atom maps and full interaction geometry belong to the original presentation. For a render-only view, render-lineage.json identifies its immutable parent artifacts. No experimental binding-mode or method-validation verdict is changed.</p></section></main>
<script id="presentation-data" type="application/json">%s</script><script>%s</script></body></html>'''%("'"+csp_hash(script)+"'","'"+csp_hash(style)+"'",style.decode(),payload,script.decode())
    encoded=html.encode()
    if len(encoded)>MAX_HTML_BYTES:refuse('PRESENT_LIMIT','HTML exceeds16 MiB')
    return encoded,{'viewer':'aidd-canvas3d','version':RENDERER_VERSION,'source':'src/aidd_docking/presentation/assets/viewer.js',
                    'script_sha256':sha(script),'style_sha256':sha(style),'license_sha256':sha(license_data),'license':'MIT','network':'none','projection':'orthographic/depth-sorted Canvas2D; original3D coordinates, not a 2D sketch'},license_data


def _write_stage(stage, source, provider):
    used_bytes=0
    def write(path,data):
        nonlocal used_bytes
        if used_bytes+len(data)>MAX_OUTPUT_BYTES:refuse('PRESENT_LIMIT','Generated contents would exceed64 MiB')
        used_bytes+=len(data)
        (stage/path).write_bytes(data)
    write('receptor.pdb',source['raw']['receptor'])
    write('preparation_manifest.json',source['raw']['preparation_manifest'])
    write('ligand_poses.sdf',source['raw']['poses.sdf'])
    write('source_provenance.json',source['raw']['provenance.json'])
    complex_data,amap=_complex(source,source['poses'][0]);write('rank1_complex.pdb',complex_data)
    warnings=['Receptor H/D atoms: '+str(sum(a['element'] in ('H','D') for a in source['atoms']))+'; no hydrogens/states/coordinates generated.',
              'Hydrogen-bond/halogen/metal classes not assessed by this provider. VdWContact is a radius-based contact, never a hydrogen bond.',
              'PDB viewing ligand occupancy1.00 is a format placeholder, not an experimental occupancy. SDF is graph authority.',
              'Retained QC/RMSD/uncertainty are copied, not rerun. Prior scientific verdicts remain unchanged.']
    if source.get('projection'):
        warnings.append(source['projection']['note'])
    p=source['provenance'];warnings.extend([json.dumps(p[k],ensure_ascii=True) for k in ('input_limitations','warnings','unobserved_receptor_model') if p.get(k)])
    from aidd_docking.review.interactions import InteractionProviderUnavailableError
    from aidd_docking.review.claims import StageEvidence
    events=[];poses=[];partial=False;occurrence=defaultdict(set);denominators=defaultdict(int)
    for pose in source['poses']:
        bundle=adapt_pose(stage,pose,source,_write=write)
        try:evidence=provider.assess_interactions(bundle,root_dir=stage)
        except InteractionProviderUnavailableError as exc:
            evidence=StageEvidence('interaction','NOT_ASSESSED',None,(str(exc),),{'outcome':'dependency_unavailable','events':[],'assessed_types':[]})
        from aidd_docking.review.claims import require_stage_evidence
        evidence=require_stage_evidence(evidence,'interaction'); ev=evidence.to_dict();metrics=ev['metrics']
        # A supported subset may PASS as interaction facts, never as full review.
        # Missing whole provider or failed analysis makes presentation PARTIAL.
        if ev['status']!='PASS' or not metrics.get('assessed_types'):partial=True
        hits=metrics.get('events',[])
        for kind in metrics.get('assessed_types',[]):denominators[kind]+=1
        for event in hits:
            if event['type'] not in metrics.get('assessed_types',[]):refuse('PRESENT_PROVIDER','Event type was not assessed')
            occurrence[event['residue'],event['type']].add(pose['id'])
        item={k:v for k,v in pose.items() if k not in ('mol','sdf')};item['interaction']=ev
        poses.append(item);events.append({'pose_id':pose['id'],'review_bundle_digest':bundle.bundle_digest,'evidence':ev,
                                       'review_verdict':'not_recomputed','claim':'Interaction stage only; existing review verdicts unchanged'})
    event_residues={res for res,kind in occurrence}
    if not event_residues<=set(source['residues']):refuse('PRESENT_PROVIDER','Unknown original interaction residue')
    visible=set(source['pocket_residues'])|event_residues
    if len(visible)>600:refuse('PRESENT_LIMIT','Display plus interaction residues exceeds600')
    display=[a for a in source['atoms'] if a['resid'] in visible]
    frequencies=[{'residue':res,'type':kind,'pose_ids':sorted(ids),'count':len(ids),'assessed_poses':denominators[kind],
                  'frequency':len(ids)/denominators[kind]} for (res,kind),ids in sorted(occurrence.items())]
    dataset={'schema_id':'aidd-presentation-v1','case_id':p['case_id'],'job_id':p['job_id'],'poses':poses,
             'receptor':display,'pocket_residues':sorted(visible),'display_selection':'whole residues within6A of any retained ligand heavy atom plus all interaction-event residues','warnings':warnings,
             'frequencies':frequencies,'interaction_denominators':dict(denominators),
             'source_result_digest':source['records']['provenance.json']['sha256'],
             'claim_boundary':{'experimental_binding_mode_proven':False,'method_validation_status_changed':False},
             'status':'PARTIAL' if partial else 'COMPLETED_WITH_LIMITS'}
    html,asset,license_data=_html(dataset);write('index.html',html);write('viewer-LICENSE.txt',license_data)
    write('data.json',encode(dataset));write('interactions.json',encode({'poses':events,'frequencies':frequencies,'assessed_pose_denominators':dict(denominators)}))
    write('atom_map.json',encode({'rank1_view_ligand':amap,'receptor_serials_unchanged':True,'receptor_atoms':source['atoms'],'pose_maps':{p['id']:p['mapping'] for p in poses}}))
    readme='''# Offline docking model presentation

Open index.html directly in an offline browser. Drag/zoom/reset and select poses;
the score, retained QC, interaction facts and warnings change together. This is a
model viewer, not an experimental binding-mode or method-validation verdict.

receptor.pdb is byte-identical to the supplied hash-bound derived receptor.
ligand_poses.sdf is byte-identical to the retained result SDF. rank1_complex.pdb
is a viewing format: receptor identity/coordinates retained, ligand uses an
unused chain, occupancy1.00 is only a format placeholder. No H is generated.
The rank1 atom map connects PDB viewing IDs to retained authoritative/PDBQT IDs.
The exported SDF graph serves as presentation authority, not as a forged copy
of the original preparation-authority file. Review bundles state this scope.

Hydrogen bonds, halogen and metal interactions are not assessed. ProLIF heavy
geometry classes and their explicit prerequisites/settings are in interactions.json.
VdWContact is a radius-based contact, not an H-bond. Missing provider, valid empty,
unsupported types and errors are distinct. Partial analysis never blocks the view.
Template H counts, where declared, are not measured H geometry. Per-pose residue
occurrence is not binding probability, affinity or biological importance.

RMSD is read only when previously assessed; otherwise the plot is a score
distribution. No fit/RMSD/energy/QC/preparation/docking was recomputed. Failed QC
poses remain visible and labeled. Existing result bytes/statuses are unchanged.
num_modes is a maximum, not a requested exact count; the retained poses alone
are shown. No publication PyMOL/PLIP/session output is provided.

Original viewing code: aidd-canvas3d1.0.1, MIT; viewer-LICENSE.txt. No CDN,
telemetry, fetch or runtime network is used. Browser usability/spatial correctness
requires separate browser testing; successful publication is not browser proof.
'''
    write('README.md',readme.encode())
    outputs={}
    total=0
    for f in sorted(stage.rglob('*')):
        if not f.is_file():continue
        b=f.read_bytes();total+=len(b);outputs[str(f.relative_to(stage))]={'sha256':sha(b),'size_bytes':len(b)}
    if total>MAX_OUTPUT_BYTES:refuse('PRESENT_LIMIT','Presentation exceeds64 MiB')
    versions={'python':platform.python_version()}
    for name in ('rdkit','prolif'):
        try:versions[name]=metadata.version(name)
        except metadata.PackageNotFoundError:versions[name]=None
    manifest={'schema_id':'aidd-presentation-manifest-v1','status':dataset['status'],'version':VERSION,'versions':versions,'viewer':asset,
              'inputs':list(source['records'].values()),'outputs':outputs,'pose_ids':[p['id'] for p in poses],
              'input_result_delivery_status':p.get('delivery_status'),'interaction_statuses':[e['evidence']['status'] for e in events],
              'browser_validation':'not_assessed_by_generator','source_frame_gate':'hash-bound retained derived-PDB/docked-PDBQT coordinate check<=0.001A',
              'limits':{'poses':20,'ligand_atoms':512,'receptor_atoms':20000,'pocket_residues':600,'events_per_pose':20000,'interaction_residue_heavy_atoms':64,'html_bytes':MAX_HTML_BYTES,'output_bytes':MAX_OUTPUT_BYTES},
              'claim_boundary':dataset['claim_boundary'],'limitations':warnings}
    write('manifest.json',encode(manifest))
    return manifest


def present(bundle,receptor,output,*,preparation_manifest=None):
    """Publish to a new directory after all gates; never mutate a source bundle."""
    return _present(bundle,receptor,output,preparation_manifest=preparation_manifest)


def _present(bundle,receptor,output,*,preparation_manifest=None,_provider=None):
    """Internal provider injection for deterministic tests, not a CLI plugin API."""
    output=plain_path(str(output),Path.cwd())
    source=checked_inputs(bundle,receptor,preparation_manifest)
    if output.exists() or not output.parent.is_dir():refuse('PRESENT_OUTPUT','Output must be fresh with an existing parent')
    inputs=[source['root'],Path(source['records']['receptor']['path']).parent,Path(source['records']['preparation_manifest']['path']).parent]
    if any(output==p or output in p.parents or p in output.parents for p in inputs):
        refuse('PRESENT_OUTPUT','Presentation must be separate from result/preparation directories')
    if _provider is None:
        from aidd_docking.review.prolif_provider import ProLIFProvider
        _provider=ProLIFProvider()
    stage=Path(tempfile.mkdtemp(prefix='.aidd-present-',dir=output.parent));reserved=None
    try:
        manifest=_write_stage(stage,source,_provider)
        for record in source['records'].values():recheck_binding(record)
        # Reserve exclusively. Replace only our own still-empty inode. This is
        # not an adversarial-filesystem authentication/security claim.
        output.mkdir(mode=0o700);reserved=output.stat().st_ino
        if output.is_symlink() or output.stat().st_ino!=reserved or any(output.iterdir()):
            refuse('PRESENT_OUTPUT','Destination changed during publication')
        os.replace(stage,output)
        return {'status':manifest['status'],'command':'present','output':str(output),'pose_count':len(manifest['pose_ids']),
                'manifest_sha256':sha((output/'manifest.json').read_bytes()),'browser_validation':'not_assessed_by_generator'}
    finally:
        if stage.exists():shutil.rmtree(stage)
        if reserved is not None and output.exists() and not output.is_symlink() and output.stat().st_ino==reserved:
            try:output.rmdir()
            except OSError:pass
