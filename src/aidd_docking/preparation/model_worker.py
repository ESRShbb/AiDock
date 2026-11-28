"""Deadline/stream-bounded model worker through the existing core process seam.

The injectable runner is trusted Python test code, never config/plugin-selected.
No process/native construction on import. Temporary input workspace is removed;
bounded stdout/stderr, candidate and records remain in the owned attempt.
"""
from __future__ import annotations

import importlib.metadata
import math
import os
from pathlib import Path
import stat
import sys
import tempfile
from time import monotonic

from aidd_docking.core.authorization import require_execute_authorized
from aidd_docking.core.process import guarded_spawn, StdlibProcessRunner
from aidd_docking.entry._io import encode, loads, plain_path, read_file, sha
from .contracts import digest
from .contracts import PreparationError
from .modeling import ModelError, topology, validate_model_plan

STREAM_CAP=131072
FILE_CAP=16*1024*1024
WORKER_FILES=('receptor_model_candidate.pdb','receptor_model_worker.json',
              'receptor_model_stdout.bin','receptor_model_stderr.bin','receptor_model_qc.json')


def _owned(directory):
    path=plain_path(str(directory),Path.cwd())
    if not path.is_dir():raise ModelError('MODEL_WORKSPACE','Existing unsymlinked owned preparation attempt required')
    return path


def write_owned(directory,name,data):
    root=_owned(directory)
    if name not in WORKER_FILES:
        raise ModelError('MODEL_WORKSPACE','Unexpected model evidence filename')
    if type(data) is dict:data=encode(data)
    if type(data) is not bytes or len(data)>FILE_CAP:
        raise ModelError('MODEL_OUTPUT_LIMIT','Model evidence exceeds finite file cap')
    fd=os.open(root/name,os.O_WRONLY|os.O_CREAT|os.O_EXCL|os.O_NOFOLLOW,0o600)
    with os.fdopen(fd,'wb') as stream:stream.write(data)


def _read_output(directory,name):
    path=plain_path(str(Path(directory)/name),Path.cwd())
    fd=os.open(path,os.O_RDONLY|os.O_NOFOLLOW|os.O_NONBLOCK)
    try:
        info=os.fstat(fd)
        if not stat.S_ISREG(info.st_mode) or info.st_nlink!=1 or info.st_size>FILE_CAP:
            raise ModelError('MODEL_OUTPUT_INVALID','Worker output must be regular, single-link and bounded')
        result=bytearray()
        while len(result)<=FILE_CAP:
            part=os.read(fd,min(65536,FILE_CAP+1-len(result)))
            if not part:break
            result.extend(part)
        if len(result)>FILE_CAP:raise ModelError('MODEL_OUTPUT_LIMIT','Worker output grew beyond cap')
        return bytes(result)
    finally:os.close(fd)


def native_settings(version,openmm_version):
    from .repair import _pdbfixer_settings
    base=_pdbfixer_settings(version,openmm_version)
    return {'adapter':'pdbfixer-internal-gaps-v2','version':version,'openmm_version':openmm_version,
        'seed':base['seed'],'platform':'CPU','missingResidues':'explicit checked internal map',
        'new_atom_placement':base['new_atom_placement'],'internal_dynamics':base['internal_dynamics'],
        'global_relaxation':False,'hydrogen_addition':False,'heterogen_deletion':False,'residue_conversion':False}


class BoundedModelAdapter:
    def __init__(self,*,runner=None):
        self.runner=runner

    def prepare_model(self,data,*,plan,authorization,work_dir):
        require_execute_authorized(authorization)
        validate_model_plan(data,plan)
        if work_dir is None:raise ModelError('MODEL_WORKSPACE','Supply the owned preparation attempt; no implicit output root')
        root=_owned(work_dir);identity=(root.stat().st_dev,root.stat().st_ino)
        # Inspect supported distribution versions before child/native construction.
        try:
            settings=native_settings(importlib.metadata.version('pdbfixer'),importlib.metadata.version('openmm'))
        except importlib.metadata.PackageNotFoundError as exc:
            raise PreparationError('DEPENDENCY_MISSING','Inspected PDBFixer/OpenMM pair required',stage='receptor_modeling') from exc
        script=Path(__file__).with_name('_model_worker.py').resolve(strict=True)
        script_hash=sha(read_file(script));python=str(Path(sys.executable).resolve(strict=True))
        runner=self.runner if self.runner is not None else StdlibProcessRunner()
        record={'schema_id':'aidd-model-worker-record-v2','source_sha256':sha(data),'plan_digest':plan['self_digest'],
            'timeout_seconds':plan['timeout_seconds'],'stream_cap_bytes':STREAM_CAP,'file_cap_bytes':FILE_CAP,
            'worker_script_sha256':script_hash,'runner_kind':'injected_test' if self.runner is not None else 'core.process.StdlibProcessRunner',
            'worker_spawn_attempts':0,'temporary_directory_removed':False,'status':'checking',
            'claim':'Worker control-flow/process evidence, not independent authentication or model accuracy'}
        candidate=None;child=None;error=None;started=monotonic();temp_path=None
        try:
            with tempfile.TemporaryDirectory(prefix='.internal-model-',dir=root) as folder:
                temp_path=Path(folder)
                request={'schema_id':'aidd-model-worker-input-v2','plan':plan,'authorization':authorization.to_dict()}
                request_blob=encode(request)
                if len(request_blob)>FILE_CAP:raise ModelError('MODEL_OUTPUT_LIMIT','Encoded worker input exceeds finite cap')
                for name,blob in [('source.pdb',data),('request.json',request_blob)]:
                    fd=os.open(temp_path/name,os.O_WRONLY|os.O_CREAT|os.O_EXCL|os.O_NOFOLLOW,0o600)
                    with os.fdopen(fd,'wb') as stream:stream.write(blob)
                argv=(python,'-I',str(script),'--workspace',str(temp_path))
                record.update(argv=list(argv),worker_spawn_attempts=1,status='running')
                outcome=guarded_spawn(argv,runner=runner,allowlist=(argv,),timeout_s=plan['timeout_seconds'],
                    max_stdout_bytes=STREAM_CAP,max_stderr_bytes=STREAM_CAP,cwd=str(temp_path))
                record.update(returncode=outcome.returncode,timed_out=outcome.timed_out,violation=outcome.violation,
                    stdout_sha256=sha(outcome.stdout),stdout_bytes=len(outcome.stdout),
                    stderr_sha256=sha(outcome.stderr),stderr_bytes=len(outcome.stderr))
                write_owned(root,'receptor_model_stdout.bin',outcome.stdout)
                write_owned(root,'receptor_model_stderr.bin',outcome.stderr)
                if (temp_path/'candidate.pdb').exists() or (temp_path/'candidate.pdb').is_symlink():
                    candidate=_read_output(temp_path,'candidate.pdb')
                    write_owned(root,'receptor_model_candidate.pdb',candidate)
                if (temp_path/'result.json').exists() or (temp_path/'result.json').is_symlink():
                    child=loads(_read_output(temp_path,'result.json'))
                if outcome.timed_out:raise ModelError('MODEL_TIMEOUT','Bounded model worker timed out; process group killed/reaped; no retry')
                if outcome.violation:raise ModelError('MODEL_OUTPUT_LIMIT','Bounded model worker stream limit; process group killed/reaped; no retry')
                if outcome.returncode!=0:raise ModelError('MODEL_WORKER_FAILED','Stock model worker refused/failed; retained child diagnostics')
                if not candidate or type(child) is not dict or child.get('status')!='completed':
                    raise ModelError('MODEL_OUTPUT_INVALID','Successful child requires actual candidate and complete worker result')
                if sha(read_file(script))!=script_hash or (root.stat().st_dev,root.stat().st_ino)!=identity:
                    raise ModelError('MODEL_INPUT_CHANGED','Worker source/owned attempt identity changed')
                record['status']='completed'
        except Exception as exc:
            error=exc;record['status']='failed';record['failure']={'code':getattr(exc,'code','MODEL_WORKER_FAILED'),'message':str(exc)}
        finally:
            record['temporary_directory_removed']=temp_path is not None and not temp_path.exists() and not temp_path.is_symlink()
            record['wall_seconds']=max(0.,monotonic()-started)
            record['cleanup_protocol']='core process runner kills/reaps private process group; TemporaryDirectory removes input workspace'
            record['worker_result']=child
            if candidate is not None:record['candidate_sha256']=sha(candidate)
            if error is None:
                try:
                    validate_worker_settings({'adapter':'bounded-internal-model-v2','native':settings,'worker':record},
                                             plan,topology(data,plan),candidate)
                except Exception as exc:
                    error=exc;record['status']='rejected'
                    record['failure']={'code':getattr(exc,'code','MODEL_EXECUTION_EVIDENCE'),'message':str(exc)}
            write_owned(root,'receptor_model_worker.json',record)
        if error is not None:
            raise ModelError(getattr(error,'code','MODEL_WORKER_FAILED'),str(error),evidence={'model_worker':record}) from error
        result={'adapter':'bounded-internal-model-v2','native':settings,'worker':record}
        return candidate,result


def validate_worker_settings(settings,plan,info,derived):
    """Portable semantic consistency; self digests never authenticate a worker."""
    try:
        if type(settings) is not dict or set(settings)!={'adapter','native','worker'} or settings['adapter']!='bounded-internal-model-v2':
            raise ValueError('Require supported bounded worker settings')
        native=settings['native'];expected=native_settings(native['version'],native['openmm_version'])
        if digest(native)!=digest(expected):raise ValueError('Native settings contradict inspected stock behavior')
        w=settings['worker'];child=w['worker_result']
        if (w['schema_id']!='aidd-model-worker-record-v2' or w['status']!='completed' or
            w['source_sha256']!=plan['source_sha256'] or w['plan_digest']!=plan['self_digest'] or
            type(w['worker_spawn_attempts']) is not int or w['worker_spawn_attempts']!=1 or
            w['temporary_directory_removed'] is not True or type(w['returncode']) is not int or w['returncode']!=0 or w['timed_out'] is not False or
            w['violation'] is not None or w['timeout_seconds']!=plan['timeout_seconds'] or
            type(w['timeout_seconds']) not in (int,float) or
            w['stream_cap_bytes']!=STREAM_CAP or w['file_cap_bytes']!=FILE_CAP or w['candidate_sha256']!=sha(derived) or
            type(w['wall_seconds']) not in (int,float) or not math.isfinite(w['wall_seconds']) or w['wall_seconds']<0 or
            w['runner_kind'] not in ('injected_test','core.process.StdlibProcessRunner')):
            raise ValueError('Worker completion/cleanup/policy/binding metadata inconsistent')
        if (type(w['argv']) is not list or len(w['argv'])!=5 or w['argv'][1]!='-I' or w['argv'][3]!='--workspace' or
            any(type(a) is not str or not a or '\x00' in a for a in w['argv']) or
            not w['argv'][2].endswith('/_model_worker.py')):
            raise ValueError('Worker invocation differs from the fixed isolated Python entry')
        if (type(child) is not dict or child['schema_id']!='aidd-stock-model-result-v2' or child['status']!='completed' or
            child['source_sha256']!=plan['source_sha256'] or child['plan_digest']!=plan['self_digest'] or
            child['candidate_sha256']!=sha(derived) or child['native']!=native or
            child['heavy_inventory']!=sorted(info['atoms']) or
            child['heavy_connectivity']!=[list(e) for e in info['edges']]):
            raise ValueError('Stock child original-plus-new inventory/connectivity differs from explicit plan')
        for name in ('stdout','stderr'):
            if type(w[name+'_bytes']) is not int or not 0<=w[name+'_bytes']<=STREAM_CAP or not re_sha(w[name+'_sha256']):
                raise ValueError('Worker stream receipt invalid')
        if not re_sha(w['worker_script_sha256']):raise ValueError('Worker source hash required')
    except ModelError:
        raise
    except (ValueError,TypeError,KeyError,AttributeError,OverflowError) as exc:
        raise ModelError('MODEL_EXECUTION_EVIDENCE',str(exc)) from exc


def re_sha(value):
    return type(value) is str and len(value)==64 and all(c in '0123456789abcdef' for c in value)


def checked_model_artifacts(report,retained):
    """Couple published worker/QC evidence to the revalidated model report."""
    try:
        worker=report['tool_settings']['worker']
        if (loads(retained['receptor_model_worker'])!=worker or
            retained['receptor_model_candidate']!=retained['receptor_derived_pdb'] or
            loads(retained['receptor_model_qc'])!=report['model_qc']):
            raise ValueError('Published candidate/worker/QC differs from model report')
        for name in ('stdout','stderr'):
            blob=retained['receptor_model_'+name]
            if sha(blob)!=worker[name+'_sha256'] or len(blob)!=worker[name+'_bytes']:
                raise ValueError('Published model stream differs from worker record')
    except (ValueError,KeyError,TypeError) as exc:
        raise ModelError('MODEL_EXECUTION_EVIDENCE',str(exc)) from exc
