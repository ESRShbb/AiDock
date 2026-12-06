"""Closed TOML configuration, immutable resolution and read-only planning inputs."""
from __future__ import annotations

from dataclasses import dataclass
import json
import math
from pathlib import Path
import re

from ._io import EntryError, binding, encode, loads, plain_path, read_file, recheck_binding, sha

SCHEMA = "aidd-single-entry-v1"
SITE_FIRST_SCHEMA = "aidd-single-entry-v2"
DEFAULTS = {"exhaustiveness": 16, "num_modes": 20, "cpu": 1, "energy_range": 3}


def keys(value, required, optional=(), *, label):
    if type(value) is not dict:
        raise EntryError("ENTRY_CONFIG_INVALID", label+" must be a table")
    missing, unknown = set(required)-set(value), set(value)-set(required)-set(optional)
    if missing or unknown:
        raise EntryError("ENTRY_CONFIG_INVALID", f"{label}: missing={sorted(missing)}, unknown={sorted(unknown)}")


def text(value, label):
    if type(value) is not str or not value.strip() or any(ord(c)<32 or ord(c)==127 for c in value):
        raise EntryError("ENTRY_CONFIG_INVALID", label+" must be nonempty text without controls")


def boolean(value, label):
    if type(value) is not bool:
        raise EntryError("ENTRY_CONFIG_INVALID", label+" must be a boolean")


def signature(value):
    if type(value) is not str or not re.fullmatch("[0-9a-f]{64}", value):
        raise EntryError("ENTRY_CONFIG_INVALID", "Input SHA256 must be64 lowercase hex digits")


def triple(value, label, *, positive=False):
    try:
        valid = (type(value) is list and len(value)==3 and
                 all(type(v) in (int,float) and math.isfinite(v) and (not positive or v>0) for v in value))
    except OverflowError:
        valid = False
    if not valid:
        raise EntryError("ENTRY_CONFIG_INVALID", label+" requires three finite numbers"+(" >0" if positive else ""))


@dataclass(frozen=True)
class EntryConfig:
    """Resolved values are defensive copies, never a mutable caller-owned dict."""
    _json: str

    @property
    def data(self):
        return json.loads(self._json)

    def recheck(self):
        for item in self.data["bindings"]:
            recheck_binding(item)


def load_config(path):
    """Load TOML without importing scientific libraries or doing molecular diagnosis.

    Python3.10 uses the declared tomli marker dependency; it is never installed
    automatically. Config paths resolve relative to the config file, not cwd.
    """
    try:
        path = plain_path(str(path), Path.cwd())
        raw = read_file(path)
        try:
            import tomllib
        except ModuleNotFoundError:
            try:
                import tomli as tomllib
            except ModuleNotFoundError as exc:
                raise EntryError("ENTRY_TOML_UNAVAILABLE", "Python3.10 requires the declared tomli dependency") from exc
        payload = tomllib.loads(raw.decode("utf-8"))
        return _resolve(payload, path, raw)
    except EntryError:
        raise
    except (OSError, ValueError, TypeError, OverflowError) as exc:
        raise EntryError("ENTRY_CONFIG_INVALID", str(exc)) from exc


def _resolve(p, path, raw, *, _generated=None, _intake=None, _originals=(), _complex_bytes=None):
    if "complex" in p:
        from .intake import resolve_complex
        return resolve_complex(p,path,raw)
    generated={} if _generated is None else _generated
    def role_bytes(role, item):
        return generated[role] if role in generated else read_file(item["path"])
    keys(p, {"schema","job","receptor","ligand","repair","site","vina","limitations"},
         {"authorization","reference"}, label="config")
    if p["schema"] not in (SCHEMA,SITE_FIRST_SCHEMA):
        raise EntryError("ENTRY_CONFIG_INVALID", "Unsupported configuration schema")
    job, receptor, ligand, repair, site, vina = (p[k] for k in ("job","receptor","ligand","repair","site","vina"))
    keys(job, {"case_id","job_id","ligand_state_id"}, label="job")
    for key, value in job.items():
        if type(value) is not str or not re.fullmatch("[A-Za-z0-9][A-Za-z0-9_-]{0,127}", value):
            raise EntryError("ENTRY_CONFIG_INVALID", "Invalid job identity: "+key)
    keys(receptor, {"path","sha256","selection","state"}, {"provenance"}, label="receptor")
    if receptor["selection"] != "selected_protein":
        raise EntryError("ENTRY_SELECTION_REVIEW", "Supply an already-selected protein PDB; no extraction/chain deletion")
    state = receptor["state"]
    compact=p['schema']==SITE_FIRST_SCHEMA and 'template_policy' in state
    state_fields={"source_sha256","chains","termini","disulfides","ionization_confirmed"}
    keys(state,state_fields|({'template_policy'} if compact else {'templates'}),label='receptor.state')
    boolean(state["ionization_confirmed"], "receptor.state.ionization_confirmed")
    if (type(state["chains"]) is not list or not state["chains"] or
        any(type(c) is not str or len(c)!=1 for c in state["chains"]) or len(set(state["chains"]))!=len(state["chains"])):
        raise EntryError("ENTRY_CONFIG_INVALID", "Declare unique selected one-character chains")
    if compact:
        choice=state['template_policy']
        keys(choice,{'preset'},{'overrides'},label='receptor.state.template_policy')
        text(choice['preset'],'template policy preset')
        choice.setdefault('overrides',{})
        if type(choice['overrides']) is not dict:
            raise EntryError('ENTRY_CONFIG_INVALID','Template overrides must map exact residue IDs to base variants')
        for name,value in choice['overrides'].items():
            text(name,'template override residue');text(value,'template override base variant')
    else:
        if type(state["templates"]) is not dict or not state["templates"]:
            raise EntryError("ENTRY_CONFIG_INVALID", "Declare explicit residue templates")
        for name, value in state["templates"].items():
            text(name, "template residue"); text(value, "template")
    keys(state["termini"], set(state["chains"]), label="receptor.state.termini")
    for value in state["termini"].values():
        keys(value, {"n","c"}, label="termini");text(value["n"], "N terminus");text(value["c"], "C terminus")
    if type(state["disulfides"]) is not list or any(type(v) is not list or len(v)!=2 or any(type(x) is not str for x in v) for v in state["disulfides"]):
        raise EntryError("ENTRY_CONFIG_INVALID", "Disulfides must be declared residue-pair arrays")
    keys(ligand, {"source_intent","selection","sha256","state"}, {"path","smiles"}, label="ligand")
    if ligand["selection"] != "single_molecule":
        raise EntryError("ENTRY_SELECTION_REVIEW", "Select one ligand molecule/state before using this entry")
    intent = ligand["source_intent"]
    if intent not in {"smiles","sdf_2d","sdf_3d_trusted"}:
        raise EntryError("ENTRY_CONFIG_INVALID", "Declare smiles, sdf_2d or sdf_3d_trusted intent")
    if (set(ligand)&{"smiles","path"}) != ({"smiles"} if intent=="smiles" else {"path"}):
        raise EntryError("ENTRY_CONFIG_INVALID", "Supply only the matching SMILES or SDF path")
    ls = ligand["state"]
    keys(ls, {"source_sha256","state_id","confirmed","stereo"}, {"stereo_method"}, label="ligand.state")
    boolean(ls["confirmed"], "ligand.state.confirmed")
    if ls["state_id"]!=job["ligand_state_id"] or type(ls["stereo"]) is not dict:
        raise EntryError("ENTRY_CONFIG_INVALID", "Ligand state ID/stereo declaration differs")
    if "stereo_method" in ls and ls["stereo_method"] not in {"rdkit_accurate_cip_v1","rdkit_legacy_cip_v1"}:
        raise EntryError("ENTRY_CONFIG_INVALID", "Unsupported ligand.state.stereo_method")
    for name, value in ls["stereo"].items():
        text(name, "stereo identity");text(value, "stereo state")
    pocket = p['schema']==SITE_FIRST_SCHEMA and repair.get('mode')=='pocket_aware'
    keys(repair, {"mode"}, {"path","sha256","reason","altloc_choices","occupancy_profile","projection"} if pocket else {"path","sha256"}, label="repair")
    if pocket:
        text(repair.get('reason'),'repair.reason')
        choices=repair.setdefault('altloc_choices',{})
        if type(choices) is not dict or any(type(k) is not str or type(v) is not str or len(v)!=1 for k,v in choices.items()):
            raise EntryError('ENTRY_CONFIG_INVALID','altloc_choices must map exact residue IDs to observed one-character labels')
        if not {'mode','reason','altloc_choices'}<=set(repair)<={'mode','reason','altloc_choices','occupancy_profile','projection'}:
            raise EntryError('ENTRY_CONFIG_INVALID','Pocket mode uses existing atom repair; no input plan path or modeling tuning')
        if 'projection' in repair:
            from aidd_docking.preparation.projection import check_option
            check_option(repair['projection'])
            if _intake is None or 'occupancy_profile' in repair:
                raise EntryError('ENTRY_CONFIG_INVALID','Projection requires original-complex intake and observed-only occupancy')
            if 'scoring_selection' in _intake['selection']:
                raise EntryError('PROJECTION_COMPONENT', 'Terminal stub projection requires a separate source without disulfide records.')
        if 'occupancy_profile' in repair:
            from aidd_docking.preparation.occupancy import checked_profile
            if checked_profile(repair['occupancy_profile']) is None:
                raise EntryError('ENTRY_CONFIG_INVALID','Choose an explicit supported occupancy profile or omit it')
    elif repair["mode"] not in {"strict","approved_plan"} or ((set(repair)-{"mode"}) != ({"path","sha256"} if repair["mode"]=="approved_plan" else set())):
        raise EntryError("ENTRY_CONFIG_INVALID", "Choose strict or an explicit hash-bound approved repair plan")
    keys(site, {"method","frame_id","frame_source","confirmed"}, {"center","size","padding","residues"} if p['schema']==SITE_FIRST_SCHEMA else {"center","size","padding"}, label="site")
    text(site["frame_id"], "site.frame_id");text(site["frame_source"], "site.frame_source");boolean(site["confirmed"], "site.confirmed")
    if site["method"]=="explicit":
        if set(site)&{"center","size","padding","residues"}!={"center","size"}:
            raise EntryError("ENTRY_CONFIG_INVALID", "Explicit site requires center/size and no padding")
        triple(site["center"], "site.center");triple(site["size"], "site.size", positive=True)
        if max(site["size"])>30:
            raise EntryError("ENTRY_CONFIG_INVALID", "Existing site API rejects box edges >30 A; review the site")
        from aidd_docking.backends.vina import require_vina_grid_box
        try:
            require_vina_grid_box(site['size'])
        except ValueError as exc:
            raise EntryError('ENTRY_GRID_UNALIGNED', str(exc)) from exc
    elif site["method"]=="reference_ligand":
        if "reference" not in p or set(site)&{"center","size","residues"}:
            raise EntryError("ENTRY_CONFIG_INVALID", "Reference site needs a reference, no explicit center/size")
        padding = site.setdefault("padding", 6.0)
        if type(padding) not in (int,float) or padding!=6:
            raise EntryError("ENTRY_TUNING_UNSUPPORTED", "This entry freezes reference padding at6 A per side")
    elif p['schema']==SITE_FIRST_SCHEMA and site['method']=='selected_residues':
        if set(site)&{'center','size'} or type(site.get('residues')) is not list or not site['residues']:
            raise EntryError('ENTRY_CONFIG_INVALID','Selected residues require exact chain:number[insertion] IDs, no explicit center/size')
        if type(site.setdefault('padding',6.0)) not in (int,float) or site['padding']!=6:
            raise EntryError('ENTRY_TUNING_UNSUPPORTED','Generated residue sites use the same fixed6 A padding')
    else:
        raise EntryError("ENTRY_CONFIG_INVALID", "Explicit or reference_ligand site required; no blind fallback")
    if "reference" in p:
        ref = p["reference"]
        keys(ref, {"path","sha256","format","frame_id","frame_source"}, label="reference")
        text(ref["frame_id"], "reference.frame_id");text(ref["frame_source"], "reference.frame_source")
        if ref["format"] not in {"sdf","pdb"} or ref["frame_id"]!=site["frame_id"]:
            raise EntryError("ENTRY_CONFIG_INVALID", "Reference format/frame must match the supported site declaration")
    keys(vina, {"seed","seed_source","seed_policy"}, set(DEFAULTS)|{"executable"}, label="vina")
    if type(vina["seed"]) is not int or vina["seed"]<=0:
        raise EntryError("ENTRY_CONFIG_INVALID", "Write an explicit positive integer Vina seed")
    from aidd_docking.backends.vina import VINA_SEED, VINA_SEED_SOURCE
    if vina["seed_policy"]!="frozen" or vina["seed"]!=VINA_SEED or vina["seed_source"]!=VINA_SEED_SOURCE:
        raise EntryError("ENTRY_TUNING_UNSUPPORTED", "This entry requires the existing frozen seed and exact source")
    for key, default in DEFAULTS.items():
        value = vina.setdefault(key, default)
        if type(value) is not int or value!=default:
            raise EntryError("ENTRY_TUNING_UNSUPPORTED", f"Existing site/native contract supports only {key}={default}")
    auth = p.setdefault("authorization", {"allow_execute": False})
    keys(auth, {"allow_execute"}, label="authorization");boolean(auth["allow_execute"], "authorization.allow_execute")
    if type(p["limitations"]) is not list or not p["limitations"]:
        raise EntryError("ENTRY_CONFIG_INVALID", "Supply explicit modeling assumptions/limitations")
    for value in p["limitations"]:
        text(value, "limitation")
    inputs = [binding(path, "config", sha(raw))]+list(_originals)
    for role in ("receptor","ligand","repair","reference"):
        item = p.get(role)
        if item is None or "path" not in item:
            continue
        signature(item["sha256"])
        if role in generated:
            if sha(generated[role])!=item["sha256"]:
                raise EntryError("ENTRY_INPUT_CHANGED","Generated input recipe SHA differs: "+role)
        else:
            item["path"] = str(plain_path(item["path"], path.parent))
            inputs.append(binding(item["path"], role, item["sha256"]))
    if intent=="smiles":
        text(ligand["smiles"], "ligand.smiles");signature(ligand["sha256"])
        if sha(ligand["smiles"].encode())!=ligand["sha256"]:
            raise EntryError("ENTRY_INPUT_CHANGED", "SMILES hash must bind exact UTF-8 bytes")
    if state["source_sha256"]!=receptor["sha256"] or ls["source_sha256"]!=ligand["sha256"]:
        raise EntryError("ENTRY_CONFIG_INVALID", "State declarations must bind their exact source SHA256")
    from .selection import selection_record
    if _intake is None:
        p['selection_record'],original=selection_record(receptor,path.parent)
    else:
        record=_intake['selection']
        p['selection_record']={'schema_id':'aidd-input-selection-v1','selected':{'path':'inputs/receptor.pdb','sha256':receptor['sha256']},
            'original':_intake['source'],'policy':{'chains':str(record['selectors']['chains']),'water':'explicit dry receptor',
                'altloc':'protein retained for existing declared residue choices','occupancy':'original values unchanged'},
            'chemical_changes':record['chemical_changes'],'status':'reconstructed_selection','warnings':record['warnings'],
            'change_evidence':'production byte selection before preparation; authority chemical mapping assessed only during inputs'}
        original=None
    # Raw config bytes remain hash-bound/copied. Keep only the interpreted light
    # record here, so unsupported auxiliary TOML values cannot block JSON output.
    receptor.pop('provenance',None)
    if original is not None:inputs.append(original)
    # Bounded, bytes-only formatting happens in memory during plan. Execution
    # will materialize NEW copies and independently recheck this exact recipe.
    from aidd_docking.preparation.sdf_format import normalize_sdf_format
    normalized={}
    for role in ('ligand','reference'):
        item=p.get(role)
        if item is not None and 'path' in item and (role=='ligand' or item['format']=='sdf'):
            try:
                raw_sdf=role_bytes(role,item)
                if sha(raw_sdf)!=item['sha256']:
                    raise EntryError('ENTRY_INPUT_CHANGED','SDF changed during normalization intake: '+role)
                _,record=normalize_sdf_format(raw_sdf)
            except ValueError as exc:
                raise EntryError(getattr(exc,'code','ENTRY_INPUT_INVALID'),str(exc),stage='input_normalization') from exc
            if record is not None:normalized[role]=record
    if normalized:p['input_normalization']=normalized
    paths = {i["role"]:i["path"] for i in inputs}
    for a, pa in paths.items():
        for b, pb in paths.items():
            if a<b and pa==pb and {a,b} not in ({"ligand","reference"},{"receptor","receptor_original"},{"ligand","complex_authority"}):
                raise EntryError("ENTRY_PATH_ALIAS", "Input/config roles alias: "+a+"/"+b)
    if "executable" in vina:
        vina["executable"] = str(plain_path(vina["executable"], path.parent))
    if repair["mode"]=="approved_plan":
        repair["plan"] = loads(read_file(repair["path"]))
        if type(repair["plan"]) is not dict:
            raise EntryError("ENTRY_CONFIG_INVALID", "Repair plan must be an existing JSON object; scientific validation is deferred")
    if p['schema']==SITE_FIRST_SCHEMA:
        from aidd_docking.preparation.pocket import resolve_site, plan_pocket_preparation, site_context, preparation_segments
        reference = None
        if 'reference' in p:
            ref=p['reference']
            reference={'data':role_bytes('reference',ref).decode('ascii'),'format':ref['format'],
                'frame_id':ref['frame_id'],'frame_source':ref['frame_source']}
        preparation={k:repair[k] for k in ('mode','reason','altloc_choices','occupancy_profile') if k in repair} if pocket else {'mode':repair['mode']}
        if 'projection' in repair:
            preparation['projection'] = {'option': repair['projection'], 'source_sha256': _intake['source']['sha256'],
                                         'selector': _intake['selection']['selectors']}
        try:
            data=role_bytes('receptor',receptor)
            p['site_intent']=resolve_site(data,site,reference=reference,preparation=preparation)
            if compact:
                from aidd_docking.preparation.repair import diagnose_receptor
                from aidd_docking.preparation.receptor import expand_receptor_state
                diagnosis=diagnose_receptor(data,site=site_context(data,p['site_intent']),
                    altloc_choices=repair.get('altloc_choices') if pocket else None)
                segments=(preparation_segments(diagnosis) if pocket else repair['plan'].get('segments')
                          if repair['mode']=='approved_plan' else list(diagnosis['chains'].values()))
                expanded,record=expand_receptor_state(data,state,segments=segments)
                receptor['state']=state=expanded
                p['site_intent']=resolve_site(data,site,reference=reference,preparation=preparation,state_expansion=record)
            p['site_preparation']=plan_pocket_preparation(data,p['site_intent'],state,original=_complex_bytes)
        except ValueError as exc:
            raise EntryError(getattr(exc,'code','ENTRY_SITE_INVALID'),str(exc),stage='site') from exc
    for item in inputs:recheck_binding(item)
    if _intake is not None:p["complex_intake"]=_intake
    p["bindings"] = inputs
    p["config_path"], p["config_sha256"] = str(path), sha(raw)
    return EntryConfig(encode(p).decode())
