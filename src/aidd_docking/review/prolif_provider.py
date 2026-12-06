"""Optional ProLIF facts for an existing ReviewArtifactBundle, without preparation.

Heavy geometry only. Reconstruct only the already-declared Meeko heavy topology;
H counts in those explicit templates are representation, never H coordinates.
The input PDB/SDF and original review verdicts are never modified.
"""
from __future__ import annotations
import io
import math
from importlib import metadata
from pathlib import Path
from aidd_docking.entry._io import loads, read_file, sha
from aidd_docking.review.bundle import verify_bundle
from aidd_docking.review.claims import StageEvidence
from aidd_docking.review.interactions import InteractionProviderUnavailableError

SUPPORTED=('VdWContact','Hydrophobic','Cationic','Anionic','PiStacking','CationPi','PiCation')
UNASSESSED={k:'Explicit receptor hydrogen geometry unavailable; no H placement or hydrogen-bond inference' for k in ('HBDonor','HBAcceptor')}
UNASSESSED.update({k:'Outside this heavy-geometry provider contract' for k in ('XBDonor','XBAcceptor','MetalDonor','MetalAcceptor')})
SETTINGS={'VdWContact':{'tolerance':0.0,'preset':'rdkit'},'Hydrophobic':{'distance':4.5},
          'Cationic':{'distance':4.5},'Anionic':{'distance':4.5},'CationPi':{'distance':4.5,'angle':(0,30)},'PiCation':{'distance':4.5,'angle':(0,30)},
          'PiStacking':{'ftf_kwargs':{'distance':5.5,'plane_angle':(0,35),'normal_to_centroid_angle':(0,33)},
                        'etf_kwargs':{'distance':6.5,'plane_angle':(50,90),'normal_to_centroid_angle':(0,30),'intersect_radius':1.5}}}


class TopologyUnavailable(ValueError):
    """No compatible retained topology. Not a parser or execution error."""


def template_resource(manifest):
    declaration=manifest.get('adapters',{}).get('receptor',{})
    try:
        dist=metadata.distribution('meeko')
    except metadata.PackageNotFoundError as exc:
        raise TopologyUnavailable('Declared-template resource package Meeko is absent') from exc
    if dist.version!=declaration.get('meeko_version') or dist.version!='0.8.0':
        raise TopologyUnavailable('Installed Meeko template version does not match retained0.8.0 declaration')
    path=dist.locate_file('meeko/data/residue_chem_templates.json')
    try: data=read_file(path)
    except OSError as exc: raise TopologyUnavailable('Declared Meeko template JSON unavailable') from exc
    return loads(data)['residue_templates'],{'meeko_version':dist.version,'template_resource_sha256':sha(data),
           'scope':'Installed matching-version template representation, not independently authenticated original resource bytes'}


def receptor_topology(Chem, atoms, residues, manifest, templates):
    """Build bonds/charges from exact declared templates, never from distances."""
    declaration=manifest.get('adapters',{}).get('receptor',{})
    states=declaration.get('templates',{})
    segments=declaration.get('reviewed_segments')
    if set(states)!=set(residues) or not isinstance(segments,list):
        raise TopologyUnavailable('Complete effective per-residue templates and reviewed connectivity segments required')
    flattened=[r for segment in segments for r in segment]
    if len(flattened)!=len(set(flattened)) or set(flattened)!=set(residues):
        raise TopologyUnavailable('Reviewed segments do not cover the receptor exactly')
    rw=Chem.RWMol(); index={}; ports={}
    for resid,res in residues.items():
        t=templates.get(states[resid])
        if not t: raise TopologyUnavailable('Unknown declared residue template: '+states[resid])
        params=Chem.SmilesParserParams();params.removeHs=False
        mol=Chem.MolFromSmiles(t['smiles'],params)
        if mol is None or len(t['atom_name'])!=mol.GetNumAtoms():
            raise ValueError('Invalid installed template graph/name inventory')
        actual={a['name']:a for a in res['atoms'] if a['element'] not in ('H','D')}
        names={t['atom_name'][a.GetIdx()]:a for a in mol.GetAtoms() if a.GetAtomicNum()!=1}
        if len(actual)!=sum(a['element'] not in ('H','D') for a in res['atoms']) or set(actual)!=set(names):
            raise TopologyUnavailable('Declared template/observed heavy inventory differs at '+resid)
        for name,atom in names.items():
            if atom.GetSymbol()!=actual[name]['element']:raise TopologyUnavailable('Template element differs at '+resid+':'+name)
            clone=Chem.Atom(atom);clone.SetNoImplicit(True)
            clone.SetNumExplicitHs(atom.GetNumExplicitHs()+sum(n.GetAtomicNum()==1 for n in atom.GetNeighbors()))
            index[resid,name]=rw.AddAtom(clone)
        for bond in mol.GetBonds():
            a,b=bond.GetBeginAtomIdx(),bond.GetEndAtomIdx();na,nb=t['atom_name'][a],t['atom_name'][b]
            if na in names and nb in names:rw.AddBond(index[resid,na],index[resid,nb],bond.GetBondType())
        ports[resid]={('disulfide' if label=='dissulfide' else label):t['atom_name'][int(i)] for i,label in t.get('link_labels',{}).items()}
    used=set()
    def link(a,label_a,b,label_b):
        if label_a not in ports[a] or label_b not in ports[b] or (a,label_a) in used or (b,label_b) in used:
            raise TopologyUnavailable('Missing/conflicting declared connectivity ports')
        rw.AddBond(index[a,ports[a][label_a]],index[b,ports[b][label_b]],Chem.BondType.SINGLE)
        used.update(((a,label_a),(b,label_b)))
    for segment in segments:
        for a,b in zip(segment,segment[1:]):link(a,'C-term',b,'N-term')
    pairs = manifest.get('request', {}).get('receptor_state', {}).get('disulfides', [])
    native = manifest.get('receptor_disulfides')
    if native is not None:
        try:
            native_pairs = [sorted(e['residue'] for e in p['endpoints']) for p in native['pairs']]
            if sorted(native_pairs) != sorted(sorted(p) for p in pairs):
                raise ValueError('Native disulfide receipt differs from declared pairs')
        except (KeyError, TypeError, ValueError) as exc:
            raise TopologyUnavailable(str(exc)) from exc
    for pair in pairs:
        if not isinstance(pair,(list,tuple)) or len(pair)!=2:raise TopologyUnavailable('Unsupported explicit disulfide record')
        link(pair[0],'disulfide',pair[1],'disulfide')
    # The stock resource calls its SG label "disulfide" or "dissulfide" by version.
    if any((r,p) not in used for r,labels in ports.items() for p in labels):
        raise TopologyUnavailable('Unbound template ports; no inferred terminus/H/covalent state')
    mol=rw.GetMol();conf=Chem.Conformer(mol.GetNumAtoms());source=[None]*mol.GetNumAtoms()
    for ordinal,(resid,res) in enumerate(residues.items(),1):
        for a in res['atoms']:
            if a['element'] in ('H','D'):continue
            i=index[resid,a['name']]; source[i]=a
            info=Chem.AtomPDBResidueInfo();info.SetName(a['name'].rjust(4));info.SetResidueName(res['name']);info.SetResidueNumber(ordinal);info.SetChainId(res['chain']);info.SetSerialNumber(a['serial'])
            mol.GetAtomWithIdx(i).SetMonomerInfo(info);conf.SetAtomPosition(i,a['xyz'])
    mol.AddConformer(conf);Chem.SanitizeMol(mol)
    return mol,source


def element_residues(Chem, plf, residues):
    """Element-only VdW fallback: custom residues retain all disconnected atoms."""
    from prolif.residue import Residue
    whole=Chem.RWMol();sources=[];parts=[]
    for ordinal,(resid,res) in enumerate(residues.items(),1):
        local=Chem.RWMol(); subset=[]
        for a in res['atoms']:
            if a['element'] in ('H','D'):continue
            atom=Chem.Atom(a['element']);atom.SetNoImplicit(True)
            info=Chem.AtomPDBResidueInfo();info.SetName(a['name'].rjust(4));info.SetResidueName(res['name']);info.SetResidueNumber(ordinal);info.SetChainId(res['chain'])
            atom.SetMonomerInfo(info);atom.SetUnsignedProp('mapindex',len(sources))
            local.AddAtom(atom);whole.AddAtom(atom);sources.append(a);subset.append(a)
        lm=local.GetMol();lc=Chem.Conformer(len(subset))
        for i,a in enumerate(subset):lc.SetAtomPosition(i,a['xyz'])
        lm.AddConformer(lc);lm.UpdatePropertyCache(strict=False);parts.append(Residue(lm))
    wm=whole.GetMol();wc=Chem.Conformer(len(sources))
    for i,a in enumerate(sources):wc.SetAtomPosition(i,a['xyz'])
    wm.AddConformer(wc);wm.UpdatePropertyCache(strict=False)
    return plf.Molecule(wm,residues=parts),sources


class ProLIFProvider:
    provider_id='prolif-heavy-geometry-v1'

    def assess_interactions(self,bundle,*,root_dir):
        bundle=verify_bundle(bundle.to_dict(),root_dir)
        try:
            import prolif as plf
            from rdkit import Chem
        except ImportError as exc:
            raise InteractionProviderUnavailableError('Optional ProLIF/RDKit dependency unavailable; no installation attempted') from exc
        except Exception as exc:
            return StageEvidence('interaction','FAIL',self.provider_id,(str(exc)[:2000],),
                                 {'outcome':'import_failed','error_type':type(exc).__name__,'events':[],'assessed_types':[]})
        try:
            version=metadata.version('prolif')
            if version!='2.2.0':raise TopologyUnavailable('Provider supports inspected ProLIF2.2.0 only')
            refs={r.kind:r for r in bundle.artifacts}
            raw=read_file(Path(root_dir)/refs['prepared_receptor_pdb'].relative_path)
            from aidd_docking.preparation.repair import _parse
            _,residues,atoms,_,_=_parse(raw)
            if len(atoms)>20000:raise ValueError('Receptor atom limit20000')
            data=read_file(Path(root_dir)/refs['one_pose_sdf'].relative_path)
            mols=list(Chem.ForwardSDMolSupplier(io.BytesIO(data),sanitize=True,removeHs=False,strictParsing=True))
            if len(mols)!=1 or mols[0] is None:raise ValueError('Expected exactly one valid retained SDF pose')
            ligand=mols[0]
            if ligand.GetNumAtoms()>512:raise ValueError('Ligand atom limit512')
            manifest=loads(read_file(Path(root_dir)/refs['run_manifest'].relative_path))
            projection = manifest.get('receptor_projection')
            declared_projection = bundle.protocol_provenance.get('receptor_projection')
            if projection is not None or declared_projection is not None:
                if (type(projection) is not dict or projection != declared_projection or
                    projection.get('scoring_pdb_sha256') != sha(raw)):
                    raise TopologyUnavailable('Interaction source differs from the prepared scoring receptor')
            unassessed=dict(UNASSESSED);topology={};types=list(SUPPORTED)
            try:
                templates,topology=template_resource(manifest)
                receptor,source=receptor_topology(Chem,atoms,residues,manifest,templates)
                protein=plf.Molecule(receptor)
            except TopologyUnavailable as exc:
                if projection is not None:
                    raise
                protein,source=element_residues(Chem,plf,residues)
                types=['VdWContact'];unassessed.update({k:str(exc) for k in SUPPORTED if k!='VdWContact'})
                topology={'status':'unavailable','reason':str(exc),'element_only_vdw':True}
            # Display crop is not an interaction cutoff. The adapter declares
            # all original residues; analysis never silently applies6A vicinity.
            selected=set(bundle.protocol_provenance.get('analysis_residues',residues))
            if not selected<=set(residues) or len(selected)>600:raise ValueError('Pocket identity/size invalid')
            ids=[]
            for key,res in protein.residues.items():
                original={source[a.GetUnsignedProp('mapindex')]['resid'] for a in res.GetAtoms()}
                if len(original)!=1:raise ValueError('Residue mapping ambiguity')
                if next(iter(original)) in selected:
                    if res.GetNumAtoms()>64:raise ValueError('Per-residue heavy atom limit64 for bounded pair collection')
                    ids.append(key)
            lig=plf.Molecule(ligand)
            settings={k:v for k,v in SETTINGS.items() if k in types}
            fp=plf.Fingerprint(interactions=types,parameters=settings,count=True,implicit_hydrogens=False)
            def chunks():
                # Bound intermediate collection to one residue instead of
                # materializing an unbounded whole-protein event dictionary.
                for key in ids:
                    yield from fp.generate(lig,protein,residues=[key],metadata=True).items()
            events=[]
            def scalar(value):
                if isinstance(value,dict):return {str(k):scalar(v) for k,v in value.items()}
                if isinstance(value,(list,tuple)):return [scalar(v) for v in value]
                if hasattr(value,'item'):return scalar(value.item())
                if isinstance(value,(int,float)) and not isinstance(value,bool):
                    if not math.isfinite(value):raise ValueError('Nonfinite provider geometry')
                    return value
                if isinstance(value,(str,bool)) or value is None:return value
                raise ValueError('Unsupported provider metadata value')
            for pair,interactions in chunks():
                for kind,hits in interactions.items():
                    for hit in hits:
                        parent=hit['parent_indices'];pi=[int(i) for i in parent['protein']];li=[int(i) for i in parent['ligand']]
                        if not pi or not li or any(i<0 or i>=len(source) for i in pi) or any(i<0 or i>=ligand.GetNumAtoms() for i in li):raise ValueError('Invalid provider parent map')
                        if kind=='VdWContact' and any(ligand.GetAtomWithIdx(i).GetAtomicNum()==1 for i in li):continue
                        originals=[source[i] for i in pi];resids={a['resid'] for a in originals}
                        if len(resids)!=1:raise ValueError('Ambiguous protein residue event')
                        resid=next(iter(resids));rr=residues[resid]
                        events.append({'type':kind,'residue':resid,'chain':rr['chain'],'number':rr['number'],'insertion':rr['insertion'],
                            'resname':rr['name'],'protein_atom_serials':[a['serial'] for a in originals],
                            'protein_atom_names':[a['name'] for a in originals],'ligand_atom_indices':li,
                            'geometry':scalar({k:v for k,v in hit.items() if k not in ('indices','parent_indices')})})
                        if len(events)>20000:raise ValueError('Provider event limit20000; result not complete')
            return StageEvidence('interaction','PASS',self.provider_id,('Interaction facts only; no pose/biological acceptance claim',),
                {'outcome':'assessed_empty' if not events else 'assessed','events':events,'assessed_types':types,
                 'not_assessed_types':unassessed,'settings':{'parameters':settings,'SMARTS_and_radii':'inspected ProLIF2.2.0 defaults; templates retain declared state','count':True,'vdw_ligand_hydrogen_events':'excluded; retained heavy atoms only','residues':'all supplied receptor residues; <=600 residues/64 heavy atoms each; one-residue chunks; no vicinity filter'},
                 'prolif_version':version,'topology':topology,
                 **({'receptor_projection': projection} if projection is not None else {}),
                 'receptor_hydrogen_atoms':sum(a['element'] in ('H','D') for a in atoms),
                 'hydrogen_geometry_generated':False,'claim':'Pose occurrence is not probability or biological importance; VdWContact is a radius-based contact, not an H-bond'})
        except Exception as exc:
            # A parse/calculation failure is explicit FAIL, never valid-empty or
            # optional-dependency absence. Integrity verification ran above.
            return StageEvidence('interaction','FAIL',self.provider_id,(str(exc)[:2000],),{'outcome':'execution_failed','error_type':type(exc).__name__,'events':[],'assessed_types':[]})
