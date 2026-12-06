"""Installed-script and python -m entry; same implementation as the Python API."""
from __future__ import annotations

import argparse
import sys

from ._io import EntryError, encode
from .workflow import run


def main(argv=None):
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv[:1] == ['preflight']:
        return _preflight_main(argv[1:])
    parser = argparse.ArgumentParser(prog="aidd-docking")
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser('preflight', help='Advisory raw-input diagnostics; never authorizes a job')
    for name in ("plan","inputs","run"):
        command = commands.add_parser(name)
        command.add_argument("--config", required=True)
        command.add_argument("--run-dir", required=True)
    preflight = commands.add_parser("check-vina", help="Explicit version probe only; no preparation or docking")
    preflight.add_argument("--executable")
    presentation = commands.add_parser("present", help="Explicit offline view of existing results; no preparation or docking")
    presentation.add_argument("--bundle", required=True)
    presentation.add_argument("--receptor", required=True)
    presentation.add_argument("--output", required=True)
    presentation.add_argument("--preparation-manifest")
    complexes = commands.add_parser("export-complexes", help="Text-only all-rank retained complexes; no preparation, docking or rendering")
    complexes.add_argument("--bundle", required=True)
    complexes.add_argument("--receptor", required=True)
    complexes.add_argument("--output", required=True)
    complexes.add_argument("--preparation-manifest")
    args = parser.parse_args(argv)
    try:
        if args.command=="export-complexes":
            from aidd_docking.presentation import export_complexes
            report = export_complexes(args.bundle,args.receptor,args.output,preparation_manifest=args.preparation_manifest)
        elif args.command=="present":
            from aidd_docking.presentation import present
            report = present(args.bundle,args.receptor,args.output,preparation_manifest=args.preparation_manifest)
        elif args.command=="check-vina":
            from aidd_docking.backends.vina_native import resolve_vina_executable, SUPPORTED_VINA_VERSION
            from aidd_docking.core.authorization import AuthorizationPolicy
            # This explicit command authorizes only the resolver's --version
            # probe. It never enters the molecular entry or any stage adapter.
            executable = resolve_vina_executable(args.executable, authorization=AuthorizationPolicy(allow_execute=True))
            report = {"status":"compatible", "command":"check-vina", "scope":"version_probe_only",
                      "required_version":SUPPORTED_VINA_VERSION, "executable":executable.to_dict(),
                      "compatibility":"supported_version_banner", "official_build_authentication":"not_assessed",
                      "version_probe_spawn_attempts":1, "docking_spawn_attempts":0, "preparation_attempted":False,
                      "claim":"Banner compatibility and local file hash only; not official-build authenticity or scientific validation"}
        else:
            report = run(args.config, args.run_dir, mode="execute" if args.command=="run" else args.command)
    except Exception as exc:
        report = {"status":"blocked" if getattr(exc,"blocked",True) else "failed",
                  "code":getattr(exc,"code","ENTRY_FAILED"),"stage":getattr(exc,"stage","entry"),"message":str(exc)}
        if isinstance(exc,EntryError) or args.command=="check-vina" or hasattr(exc, "evidence"):
            report["evidence"] = getattr(exc,"evidence",{})
        sys.stderr.write(encode(report).decode())
        return 2 if report["status"]=="blocked" else 1
    sys.stdout.write(encode(report).decode())
    return 0 if report["status"] in {"planned","inputs_completed","completed","completed_with_unassessed_checks","replayed","compatible","PARTIAL","COMPLETED_WITH_LIMITS","exported"} else 1


def _preflight_main(argv):
    from .preflight import preflight, format_text
    class InputParser(argparse.ArgumentParser):
        def error(self, message):
            raise ValueError(message)
    parser = InputParser(prog='aidd-docking preflight', description='Read-only advice, not execution approval')
    parser.add_argument('--complex', required=True, dest='complex_pdb')
    parser.add_argument('--model', required=True, type=int)
    parser.add_argument('--chain', required=True, action='append', dest='chains')
    parser.add_argument('--reference-chain', required=True)
    parser.add_argument('--reference-number', required=True)
    parser.add_argument('--reference-insertion', default='')
    parser.add_argument('--reference-name', required=True)
    parser.add_argument('--reference-altloc', default='')
    parser.add_argument('--authority-sdf', required=True)
    parser.add_argument('--padding', default=6.0, type=float, help='Fixed 6.0 A; no smaller-box workaround')
    parser.add_argument('--format', choices=('json', 'text'), default='json')
    try:
        args = vars(parser.parse_args(argv))
        output_format = args.pop('format')
        args['reference'] = {k: args.pop('reference_' + k) for k in ('chain', 'number', 'insertion', 'name')}
        report = preflight(**args)
    except Exception as exc:
        # Invocation, IO and unexpected internal errors are not molecular
        # blocker findings and never turn into compatible/approval status.
        sys.stderr.write(encode({'schema_id': 'aidd-preflight-v1', 'status': 'ERROR',
            'code': getattr(exc, 'code', 'PREFLIGHT_ERROR'), 'message': str(exc), 'exit_code': 1}).decode())
        return 1
    sys.stdout.write(format_text(report) if output_format == 'text' else encode(report).decode())
    return report['exit_code']


__all__ = ["main"]
