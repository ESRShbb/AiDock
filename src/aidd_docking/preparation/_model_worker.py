"""Fixed isolated child entry for stock PDBFixer internal-gap hypotheses only."""
from __future__ import annotations

# -I ignores user PYTHONPATH; bootstrap only this worker's installed/source tree.
if __name__=='__main__' and not __package__:
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[2]))

import argparse
import io
import os
from pathlib import Path

from aidd_docking.core.authorization import AuthorizationPolicy, require_execute_authorized
from aidd_docking.entry._io import encode, loads, plain_path, read_file, sha
from aidd_docking.preparation._keys import residue_key
from aidd_docking.preparation.modeling import ModelError, topology, validate_model_plan
from aidd_docking.preparation.model_worker import native_settings


def stock_model(data,plan,authorization):
    require_execute_authorized(authorization)
    validate_model_plan(data,plan);expected=topology(data,plan)
    # Reuse the existing inspected optional-runtime loader, not another import
    # path/launcher or a dependency monkeypatch. This gates versions BEFORE construction.
    from aidd_docking.preparation.repair import _pdbfixer_runtime, _parse
    versions,PDBFixer,Platform,PDBFile=_pdbfixer_runtime()
    native=native_settings(versions['version'],versions['openmm_version'])
    fixer=PDBFixer(pdbfile=io.StringIO(data.decode('ascii')),platform=Platform.getPlatformByName('CPU'))
    chains=list(fixer.topology.chains())
    if len(chains)!=1 or chains[0].id!=expected['chain']:
        raise ModelError('MODEL_TOOL_IDENTITY','Stock observed chains differ from selected original chain')
    observed=list(chains[0].residues())
    observed_ids=[residue_key(r.chain.id,r.id,getattr(r,'insertionCode',None)) for r in observed]
    original_order=list(dict.fromkeys(a['resid'] for a in expected['source_atoms'].values()))
    if observed_ids!=original_order:raise ModelError('MODEL_TOOL_IDENTITY','Stock original IDs/order differ')
    fixer.findMissingResidues()
    requested={(chains[0].index,observed_ids.index(g['right'])):[r['name'] for r in g['residues']] for g in plan['gaps']}
    # Supported public selection field. Names/IDs have already been bound to
    # deposited SEQRES+REMARK465 and checked numeric insertion behavior.
    fixer.missingResidues=requested
    fixer.findMissingAtoms()
    proposed={(residue_key(r.chain.id,r.id,getattr(r,'insertionCode',None)),a.name) for r,aa in fixer.missingAtoms.items() for a in aa}
    proposed|={(residue_key(r.chain.id,r.id,getattr(r,'insertionCode',None)),a) for r,aa in fixer.missingTerminals.items() for a in aa}
    original_additions={tuple(k.split('/')) for k in set(expected['atoms'])-set(expected['source_atoms']) if k.split('/')[0] not in expected['modeled']}
    if proposed!=original_additions:
        raise ModelError('MODEL_TOOL_COVERAGE','Stock original-atom completion differs from checked named inventory')
    fixer.addMissingAtoms(seed=native['seed'])
    inventory=sorted(residue_key(a.residue.chain.id,a.residue.id,getattr(a.residue,'insertionCode',None))+'/'+a.name
                     for a in fixer.topology.atoms() if a.element.symbol!='H')
    bonds=sorted({tuple(sorted(residue_key(a.residue.chain.id,a.residue.id,getattr(a.residue,'insertionCode',None))+'/'+a.name for a in pair))
                  for pair in fixer.topology.bonds() if all(a.element.symbol!='H' for a in pair)})
    if inventory!=sorted(expected['atoms']) or bonds!=expected['edges']:
        raise ModelError('MODEL_TOOL_COVERAGE','Stock inserted IDs/names/full heavy connectivity differ from explicit plan')
    stream=io.StringIO();PDBFile.writeFile(fixer.topology,fixer.positions,stream,keepIds=True)
    raw=stream.getvalue().encode('ascii');rows,_,atoms,_,_=_parse(raw)
    # Restore source occupancy/B-factor metadata only, never coordinates to hide
    # stock movement. The parent independently checks every retained coordinate.
    source_rows,_,source_atoms,_,_=_parse(data)
    metadata={(a['resid'],a['name']):source_rows[a['line']][54:66] for a in source_atoms}
    for atom in atoms:
        value=metadata.get((atom['resid'],atom['name']))
        if value is not None:
            line=rows[atom['line']];rows[atom['line']]=line[:54]+value+line[66:]
    derived=''.join(rows).encode('ascii')
    result={'schema_id':'aidd-stock-model-result-v2','status':'completed',
        'source_sha256':sha(data),'plan_digest':plan['self_digest'],'candidate_sha256':sha(derived),
        'native':native,'heavy_inventory':inventory,'heavy_connectivity':[list(e) for e in bonds],
        'claim':'ONE stock-generated hypothesis, not validated loop accuracy; parent still must check closure/QC'}
    return derived,result


def _write(root,name,data):
    fd=os.open(root/name,os.O_WRONLY|os.O_CREAT|os.O_EXCL|os.O_NOFOLLOW,0o600)
    with os.fdopen(fd,'wb') as stream:stream.write(data)


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--workspace',required=True)
    args=parser.parse_args(argv);root=plain_path(args.workspace,Path.cwd())
    try:
        request=loads(read_file(root/'request.json'))
        if type(request) is not dict or set(request)!={'schema_id','plan','authorization'} or request['schema_id']!='aidd-model-worker-input-v2':
            raise ModelError('MODEL_PLAN','Invalid closed worker input')
        authorization=AuthorizationPolicy.from_dict(request['authorization'])
        require_execute_authorized(authorization)
        data=read_file(root/'source.pdb')
        candidate,result=stock_model(data,request['plan'],authorization)
        _write(root,'candidate.pdb',candidate);_write(root,'result.json',encode(result))
        return 0
    except Exception as exc:
        _write(root,'result.json',encode({'schema_id':'aidd-stock-model-result-v2','status':'failed',
            'code':getattr(exc,'code','MODEL_WORKER_FAILED'),'message':str(exc)}))
        return 2


if __name__=='__main__':
    raise SystemExit(main())
