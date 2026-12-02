"""Explicit multi-pose -> existing single-pose review wire adapter."""
from pathlib import Path
from aidd_docking.entry._io import encode, sha
from aidd_docking.core.artifacts import ArtifactRef
from aidd_docking.review.bundle import verify_bundle
from aidd_docking.core.attestation import attest_bundle
from aidd_docking.review.contracts import BUNDLE_SCHEMA_VERSION
from aidd_docking.review.profile import init_target_profile


def adapt_pose(root, pose, source, *, _write=None):
    """Use retained exported graph authority; do not forge upstream file identity."""
    root=Path(root); base='review/'+pose['id']; folder=root/base; folder.mkdir(parents=True)
    write=_write if _write is not None else lambda path,data:(root/path).write_bytes(data)
    write(base+'/one_pose.sdf',pose['sdf'])
    write(base+'/exported_graph.sdf',pose['sdf'])
    profile=init_target_profile(receptor_path=root/'receptor.pdb',receptor_id=source['records']['receptor']['sha256'],root_dir=root)
    write(base+'/target_profile.json',encode(profile))
    paths={'prepared_receptor_pdb':'receptor.pdb','one_pose_sdf':base+'/one_pose.sdf',
           'authoritative_ligand_sdf':base+'/exported_graph.sdf','run_manifest':'preparation_manifest.json',
           'target_profile':base+'/target_profile.json'}
    refs=[]
    for kind,path in paths.items():
        b=(root/path).read_bytes()
        refs.append(ArtifactRef(kind,path,sha(b),len(b),'application/json' if path.endswith('.json') else 'chemical/x-mdl-sdfile' if path.endswith('.sdf') else 'chemical/x-pdb','aidd_docking.presentation').to_dict())
    p=source['provenance']
    data=dict(bundle_schema_version=BUNDLE_SCHEMA_VERSION,source_engine_id='rigid',source_engine_api_version='native-results-v1',
              source_result_schema_version=p['schema_id'],case_id=p['case_id'],job_id=p['job_id'],pose_id=pose['id'],artifacts=refs,
              protocol_provenance={'graph_authority':'retained exported SDF graph; not independent original authoritative file bytes',
                                   'upstream_authoritative_claim':next(r['sha256'] for r in p['inputs'] if r['role']=='preparation:ligand_authoritative'),
                                   'display_pocket_residues':source['pocket_residues'],'analysis_residues':list(source['residues']),'presentation_only':True,'hydrogen_generation':False,'rmsd_recomputed':False},
              environment_provenance={'presentation_adapter':'1.0.0'},source_result_digest=source['records']['provenance.json']['sha256'],bundle_digest='0'*64)
    if source.get('projection'):
        data['protocol_provenance']['receptor_projection'] = source['projection']
    attested=attest_bundle(data)
    checked=verify_bundle(attested,root)
    write(base+'/bundle.json',encode(attested))
    return checked
