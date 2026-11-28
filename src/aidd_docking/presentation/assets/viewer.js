/* aidd-canvas3d 1.0.1. Original orthographic 3D viewer. MIT, see LICENSE.
 * Coordinates and graph edges are retained data, never generated here.
 */
(() => {
  'use strict';
  const data = JSON.parse(document.getElementById('presentation-data').textContent);
  const byId = id => document.getElementById(id);
  const text = (id, value) => { byId(id).textContent = value; };
  const json = value => JSON.stringify(value, null, 2);
  const make = (tag, value) => { const e = document.createElement(tag); if (value !== undefined) e.textContent = value; return e; };
  const canvas = byId('view'), ctx = canvas.getContext('2d');
  const colors = {C:'#4bc9b0',N:'#6ba6ff',O:'#ff766d',S:'#f3d453',P:'#eb9b49',F:'#b3e88e',Cl:'#b3e88e',Br:'#c69676',I:'#bc96db',H:'#eee'};
  let selected = 0, yaw = 0, pitch = 0, zoom = 1, drag = null, projected = [], chosen = null;
  const all = [...data.receptor.map(a=>a.xyz), ...data.poses.flatMap(p=>p.atoms.map(a=>a.xyz))];
  const bounds = [0,1,2].map(i=>[Math.min(...all.map(p=>p[i])),Math.max(...all.map(p=>p[i]))]);
  const center = bounds.map(p=>(p[0]+p[1])/2);
  const span = Math.max(10,...bounds.map(p=>p[1]-p[0]));
  const receptor = new Map(data.receptor.map(a=>[a.serial,a]));
  function project(xyz) {
    const [x,y,z] = xyz.map((v,i)=>v-center[i]);
    const c = Math.cos(yaw), s = Math.sin(yaw), cp = Math.cos(pitch), sp = Math.sin(pitch);
    const xx = c*x+s*z, zz = -s*x+c*z;
    const yy = cp*y-sp*zz, depth = sp*y+cp*zz;
    const scale = Math.min(canvas.width,canvas.height)*0.72/span*zoom;
    return [canvas.width/2+xx*scale,canvas.height/2-yy*scale,depth,scale];
  }
  function centroid(points) { return [0,1,2].map(i=>points.reduce((s,p)=>s+p[i],0)/points.length); }
  function draw() {
    const pose = data.poses[selected];
    ctx.clearRect(0,0,canvas.width,canvas.height); ctx.fillStyle='#101d2b';ctx.fillRect(0,0,canvas.width,canvas.height);
    const nodes = data.receptor.filter(a=>!['H','D'].includes(a.element)).map(a=>({p:project(a.xyz),a,role:'receptor'}));
    nodes.push(...pose.atoms.filter(a=>a.element!=='H').map(a=>({p:project(a.xyz),a,role:'ligand'})));
    nodes.sort((a,b)=>a.p[2]-b.p[2]); projected = nodes;
    // Source ligand bonds only; no inferred protein bonds or H geometry.
    for (const bond of pose.bonds) {
      const a=pose.atoms[bond.a],b=pose.atoms[bond.b];if(a.element==='H'||b.element==='H')continue;
      const pa=project(a.xyz),pb=project(b.xyz);ctx.strokeStyle='#d8ebf1';ctx.lineWidth=bond.order>=2?4:2.5;
      ctx.beginPath();ctx.moveTo(pa[0],pa[1]);ctx.lineTo(pb[0],pb[1]);ctx.stroke();
    }
    const events=pose.interaction.metrics.events || [];
    if(byId('contacts').checked) {
      events.slice(0,500).forEach((event,index)=>{
        const pp=event.protein_atom_serials.map(i=>receptor.get(i)).filter(Boolean).map(a=>a.xyz);
        const lp=event.ligand_atom_indices.map(i=>pose.atoms[i].xyz);if(!pp.length||!lp.length)return;
        const a=project(centroid(pp)),b=project(centroid(lp));
        ctx.strokeStyle=chosen===index?'#fff170':'#b68cda';ctx.lineWidth=chosen===index?3:1;ctx.setLineDash([5,5]);
        ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.stroke();ctx.setLineDash([]);
        if(chosen===index){ctx.fillStyle='#fff170';ctx.font='16px sans-serif';ctx.fillText(event.type+' '+event.residue,(a[0]+b[0])/2,(a[1]+b[1])/2);}
      });
    }
    for(const node of nodes) {
      const [x,y,,scale]=node.p; const r=Math.max(node.role==='ligand'?3:1.8,Math.min(12,scale*(node.role==='ligand'?0.22:0.13)));
      ctx.fillStyle=node.role==='ligand'?(colors[node.a.element]||'#dc9ed4'):'#8a9fb6';ctx.globalAlpha=node.role==='ligand'?1:0.7;
      ctx.beginPath();ctx.arc(x,y,r,0,Math.PI*2);ctx.fill();ctx.globalAlpha=1;
    }
    ctx.fillStyle='#eee';ctx.font='16px sans-serif';ctx.fillText(pose.id+' | retained 3D coordinates',16,27);
    ctx.font='13px sans-serif';ctx.fillText('Grey: receptor heavy atoms · colored: ligand · dashed: labeled interaction facts',16,canvas.height-16);
    text('spatial-status',`${data.receptor.length} pocket atoms · ${pose.atoms.length} ligand atoms · ${events.length} interaction events${events.length>500?' (first500 drawn; all retained in JSON)':''} · orthographic3D`);
  }
  function table(headers,rows,action) {
    const t=make('table'), head=make('thead'),tr=make('tr');headers.forEach(h=>tr.append(make('th',h)));head.append(tr);t.append(head);
    const body=make('tbody');rows.forEach((row,i)=>{const r=make('tr');row.forEach(v=>r.append(make('td',v)));if(action){r.tabIndex=0;r.addEventListener('click',()=>action(i));r.addEventListener('keydown',e=>{if(e.key==='Enter')action(i);});}body.append(r);});t.append(body);return t;
  }
  // Display-only helpers: retain literal values and identities; never edit data.
  const fieldLabels = {
    status:'Retained status', profile:'Retained policy profile', scope:'Recorded scope',
    cutoff_angstrom:'Recorded distance criterion (Å)', affects_score:'Affects stored score (retained flag)',
    affects_qc_status:'Affects stored QC status (retained flag)',
    minimum_heavy_distance_angstrom:'Minimum retained heavy-atom distance (Å)',
    within_4_angstrom:'Within 4 Å (retained flag)', pocket_local_model_uncertainty:'Pocket-local model uncertainty (retained flag)',
    source_result_digest:'Source result SHA256', claim_boundary:'Retained claim boundary',
    experimental_binding_mode_proven:'Experimental binding mode proven (retained flag)',
    method_validation_status_changed:'Method-validation status changed (retained flag)',
    not_assessed_types:'Types not assessed / recorded reasons', assessed_types:'Assessed types',
    findings:'Recorded findings', settings:'Recorded provider settings', outcome:'Recorded outcome'
  };
  function valueText(value) {
    if(value === undefined || value === null) return 'not provided (unknown)';
    if(value === '') return 'recorded empty text';
    return String(value);
  }
  function valueView(value, key='') {
    if(Array.isArray(value)) {
      if(key === 'atoms') {
        const detail=make('details');detail.append(make('summary',`Retained atom records (${value.length})`),valueView(value));return detail;
      }
      if(!value.length) return make('p','Recorded empty list; no additional assessment is implied.');
      const list=make('ul');value.forEach(item=>{const li=make('li');li.append(valueView(item));list.append(li);});return list;
    }
    if(value !== null && typeof value === 'object') {
      const entries=Object.entries(value);
      if(!entries.length) return make('p','Recorded empty object; assessment fields are not provided.');
      const list=make('dl');list.className='retained-fields';
      entries.forEach(([name,item])=>{const label=Object.prototype.hasOwnProperty.call(fieldLabels,name) ? fieldLabels[name] : name.replace(/_/g,' ');const dd=make('dd');dd.append(valueView(item,name));list.append(make('dt',label),dd);});return list;
    }
    const node=make('span',valueText(value));
    if(value==='fail' || value==='failed' || value==='FAIL') node.className='status-failed';
    if(value==='not_assessed' || value==='NOT_ASSESSED' || value===null || value===undefined) node.className='status-unknown';
    return node;
  }
  function warningView(value) {
    // Historical warning fields can themselves contain serialized JSON. Decode
    // only a display copy; preserve the original in the raw disclosure/payload.
    if(typeof value==='string' && /^[\s]*[\[{]/.test(value)) {
      try { const decoded=JSON.parse(value); if(decoded!==null && typeof decoded==='object') return valueView(decoded); }
      catch(error) { if(!(error instanceof SyntaxError)) throw error; }
    }
    return valueView(value);
  }
  function showUncertainty(value) {
    const host=byId('uncertainty');host.replaceChildren();
    text('uncertainty-raw',value===undefined?'Field not provided in retained data.':json(value));
    if(value===undefined || value===null) {
      host.append(make('p','Retained pose uncertainty context: not provided (unknown), not an assessed absence of uncertainty.'));return;
    }
    if(typeof value!=='object' || Array.isArray(value)) {host.append(valueView(value));return;}
    const metadata=Object.fromEntries(Object.entries(value).filter(([key])=>key!=='residues'));
    host.append(valueView(metadata));
    if(!Object.prototype.hasOwnProperty.call(value,'residues')) {host.append(make('p','Residue records: not provided (unknown).'));return;}
    if(!Array.isArray(value.residues)) {host.append(make('p','Retained residue field (as supplied):'),valueView(value.residues));return;}
    if(!value.residues.length) {host.append(make('p','Recorded residue list is empty; no additional assessment is implied.'));return;}
    const rows=value.residues.map(row=>row!==null && typeof row==='object' && !Array.isArray(row)
      ? [row.residue,row.minimum_heavy_distance_angstrom,row.within_4_angstrom,row.pocket_local_model_uncertainty].map(valueText)
      : [valueText(row),'not provided (unknown)','not provided (unknown)','not provided (unknown)']);
    const t=table(['Original residue ID','Minimum retained heavy-atom distance (Å)','Within 4 Å (retained flag)','Pocket-local model uncertainty (retained flag)'],rows);
    t.className='wrap-table';host.append(t);
    const columns=new Set(['residue','minimum_heavy_distance_angstrom','within_4_angstrom','pocket_local_model_uncertainty']);
    const additional=value.residues.filter(row=>row!==null && typeof row==='object' && !Array.isArray(row)).map(row=>{
      const entries=Object.entries(row).filter(([key])=>!columns.has(key));
      return entries.length ? {residue:row.residue,...Object.fromEntries(entries)} : null;
    }).filter(row=>row!==null);
    if(additional.length) host.append(make('h4','Additional retained residue fields'),valueView(additional));
  }
  function showWarnings(pose) {
    const host=byId('warnings');host.replaceChildren();
    host.classList.toggle('failed',pose.qc.status==='fail');
    if(pose.qc.status==='fail') host.append(make('p','QC FAILED: this retained pose has failed original checks; displaying it is not acceptance.'));
    if(pose.qc.status==='not_assessed') host.append(make('p','Some retained QC is not assessed; this is not a pose PASS.'));
    if(Array.isArray(data.warnings) && data.warnings.length) {
      const list=make('ul');data.warnings.forEach(item=>{const li=make('li');li.append(warningView(item));list.append(li);});host.append(list);
    } else if(Array.isArray(data.warnings)) host.append(make('p','Recorded warning list is empty; no additional assessment is implied.'));
    else host.append(make('p','Retained warnings field:'),warningView(data.warnings));
    text('warnings-raw',data.warnings===undefined?'Field not provided in retained data.':json(data.warnings));
    showUncertainty(pose.qc.unobserved_receptor_context);
  }
  function select(index) {
    selected=index;chosen=null;byId('pose').value=String(index);const p=data.poses[index];
    text('pose-title',p.id);byId('summary').replaceChildren();
    [['Rank',p.rank],['Score (kcal/mol)',p.score],['Retained RMSD (Å)',p.rmsd===null?'not_assessed':p.rmsd],['Retained pose QC',p.qc.status]].forEach(([k,v])=>{byId('summary').append(make('dt',k),make('dd',valueText(v)));});
    text('qc',json(p.qc));
    const qcLabels={identity:'Chemical identity',stereo:'Stereochemistry',bond_lengths:'Bond geometry',box:'Confirmed box',receptor_contact:'Coarse receptor distance'};
    byId('qc-summary').replaceChildren(table(['Retained check','Status','Reason'],Object.entries(p.qc.checks).map(([k,v])=>[qcLabels[k]||k,v.status,v.reason||''])));
    showWarnings(p);
    text('event-detail','Select an interaction row for exact original mapped geometry.');
    const interaction={status:p.interaction.status,findings:p.interaction.findings,outcome:p.interaction.metrics.outcome,assessed_types:p.interaction.metrics.assessed_types,not_assessed_types:p.interaction.metrics.not_assessed_types,settings:p.interaction.metrics.settings};
    byId('interaction-status').replaceChildren(valueView(interaction));
    text('interaction-raw',json(p.interaction));
    const events=p.interaction.metrics.events||[];
    byId('events').replaceChildren(table(['Type','Residue','Ligand atoms','Protein serials','Geometry (distance Å)'],events.map(e=>[e.type,`${e.residue} ${e.resname}`,e.ligand_atom_indices.join(','),e.protein_atom_serials.join(','),json(e.geometry)]),i=>{chosen=i;text('event-detail',json(events[i]));draw();}));
    for(const el of byId('scores').querySelectorAll('tbody tr'))el.classList.toggle('selected',Number(el.dataset.pose)===index);
    for(const el of byId('heatmap').querySelectorAll('[data-pose]'))el.classList.toggle('selected',Number(el.dataset.pose)===index);
    for(const el of byId('plot').querySelectorAll('[data-pose]'))el.setAttribute('r',Number(el.dataset.pose)===index?'7':'4');
    draw();
  }
  function plot() {
    const assessed=data.poses.filter(p=>p.rmsd!==null), useRmsd=assessed.length>0;
    const points=useRmsd?assessed:data.poses;
    text('plot-label',useRmsd?`Retained assessed RMSD vs score (${assessed.length}/${data.poses.length} poses); no recomputation or acceptance threshold. X: Å, Y: kcal/mol.`:'Reference RMSD not assessed: score distribution only. X: retained rank, Y: kcal/mol.');
    const xs=points.map(p=>useRmsd?p.rmsd:p.rank),ys=points.map(p=>p.score), xmin=Math.min(...xs),xmax=Math.max(...xs),ymin=Math.min(...ys),ymax=Math.max(...ys);
    const svg=byId('plot'),ns='http://www.w3.org/2000/svg';
    const axis=document.createElementNS(ns,'path');axis.setAttribute('d','M60 15 V215 H875');axis.setAttribute('stroke','#64768a');axis.setAttribute('fill','none');svg.append(axis);
    points.forEach((p,i)=>{const e=document.createElementNS(ns,'circle');e.setAttribute('cx',60+(xs[i]-xmin)/(xmax-xmin||1)*800);e.setAttribute('cy',210-(ys[i]-ymin)/(ymax-ymin||1)*180);e.setAttribute('r','4');e.setAttribute('fill',p.qc.status==='pass'?'#167c72':'#b63045');e.dataset.pose=String(data.poses.indexOf(p));e.tabIndex=0;const label=document.createElementNS(ns,'title');label.textContent=`${p.id}: x=${xs[i]}, score=${ys[i]}`;e.append(label);e.addEventListener('click',()=>select(Number(e.dataset.pose)));e.addEventListener('keydown',event=>{if(event.key==='Enter')select(Number(e.dataset.pose));});svg.append(e);});
    [[60,235,String(xmin)],[820,235,String(xmax)],[5,210,String(ymin)],[5,30,String(ymax)]].forEach(([x,y,value])=>{const t=document.createElementNS(ns,'text');t.setAttribute('x',x);t.setAttribute('y',y);t.textContent=value;svg.append(t);});
  }
  data.poses.forEach((p,i)=>{const opt=make('option',`${p.rank} · ${p.score} kcal/mol · ${p.qc.status}`);opt.value=String(i);byId('pose').append(opt);});
  byId('pose').addEventListener('change',e=>select(Number(e.target.value)));
  byId('reset').addEventListener('click',()=>{yaw=0;pitch=0;zoom=1;draw();});
  byId('contacts').addEventListener('change',draw);
  canvas.addEventListener('pointerdown',e=>{drag=[e.clientX,e.clientY];canvas.setPointerCapture(e.pointerId);});
  canvas.addEventListener('pointermove',e=>{if(!drag)return;yaw+=(e.clientX-drag[0])*0.01;pitch+=(e.clientY-drag[1])*0.01;drag=[e.clientX,e.clientY];draw();});
  canvas.addEventListener('pointerup',()=>{drag=null;});canvas.addEventListener('pointercancel',()=>{drag=null;});
  canvas.addEventListener('wheel',e=>{e.preventDefault();zoom=Math.min(8,Math.max(0.2,zoom*Math.exp(-e.deltaY*0.001)));draw();},{passive:false});
  canvas.addEventListener('keydown',e=>{const actions={ArrowLeft:()=>yaw-=0.1,ArrowRight:()=>yaw+=0.1,ArrowUp:()=>pitch-=0.1,ArrowDown:()=>pitch+=0.1,'+':()=>zoom=Math.min(8,zoom*1.1),'-':()=>zoom=Math.max(0.2,zoom/1.1)};if(actions[e.key]){e.preventDefault();actions[e.key]();draw();}});
  canvas.addEventListener('click',e=>{const rect=canvas.getBoundingClientRect(),x=(e.clientX-rect.left)*canvas.width/rect.width,y=(e.clientY-rect.top)*canvas.height/rect.height;
    const near=projected.filter(n=>Math.hypot(n.p[0]-x,n.p[1]-y)<12).sort((a,b)=>b.p[2]-a.p[2])[0];
    if(near)text('spatial-status',near.role==='ligand'?`Ligand authoritative index ${near.a.index} ${near.a.element}; original XYZ ${near.a.xyz.join(', ')}`:`Receptor ${near.a.resid} ${near.a.name} serial ${near.a.serial}; original XYZ ${near.a.xyz.join(', ')}`);
  });
  text('case',`${data.case_id} · ${data.job_id} · ${data.status}`);byId('limits').replaceChildren(valueView({status:data.status,source_result_digest:data.source_result_digest,claim_boundary:data.claim_boundary}));
  text('limits-raw',json({source_result_digest:data.source_result_digest,warnings:data.warnings,claim_boundary:data.claim_boundary}));
  const scoreTable=table(['Pose','Score (kcal/mol)','Retained RMSD (Å)','QC'],data.poses.map(p=>[p.id,p.score,p.rmsd===null?'NA':p.rmsd,p.qc.status]),select);
  [...scoreTable.querySelectorAll('tbody tr')].forEach((r,i)=>r.dataset.pose=String(i));byId('scores').append(scoreTable);
  const keys=[...new Set(data.frequencies.map(f=>f.residue+'|'+f.type))];
  const heat=table(['Residue / type',...data.poses.map(p=>String(p.rank)),'Occurrence'],keys.map(key=>{const f=data.frequencies.find(x=>x.residue+'|'+x.type===key);return [key,...data.poses.map(p=>p.interaction.metrics.assessed_types.includes(f.type)?(f.pose_ids.includes(p.id)?'1':'0'):'NA'),`${f.count}/${f.assessed_poses}`];}));
  for(const row of heat.querySelectorAll('tbody tr'))[...row.children].forEach((cell,j)=>{if(j>0&&j<=data.poses.length){cell.dataset.pose=String(j-1);cell.classList.add(cell.textContent==='1'?'hit':'empty');cell.addEventListener('click',()=>select(j-1));}});
  byId('heatmap').append(heat);if(!keys.length)byId('heatmap').append(make('p','No recorded interaction events. Consult per-pose assessed types/outcomes: unavailable is not valid-empty.'));
  plot();select(0);
  // Read-only numerical inspection supports spatial browser checks, not a
  // substitute for actual rendering/interaction checks.
  window.aiddPresentation=Object.freeze({snapshot:()=>JSON.parse(JSON.stringify({poseId:data.poses[selected].id,selected,yaw,pitch,zoom,center,span,ligand:data.poses[selected].atoms,projectedLigand:data.poses[selected].atoms.map(a=>({index:a.index,xyz:a.xyz,screen:project(a.xyz)})),receptor:data.receptor,events:data.poses[selected].interaction.metrics.events||[],chosenEvent:chosen})),selectPose:i=>{if(Number.isInteger(i)&&i>=0&&i<data.poses.length)select(i);}});
})();
