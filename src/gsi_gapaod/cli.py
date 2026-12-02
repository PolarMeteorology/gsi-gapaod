"""Small JSON-based command-line interface; never launches WRF implicitly."""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import sys
import tempfile

from . import __version__
from .diagnostics import analyze_cycle, aggregate_reports
from .observations import prepare_observations, validate_observations
from .restart import transfer_aerosols


def _check_destination(path):
    if path is not None:
        path = Path(path)
        if path.exists() or path.is_symlink():
            raise FileExistsError(f"Refusing to overwrite report: {path}")
        if not path.parent.is_dir():
            raise FileNotFoundError(path.parent)


def _report(value, path):
    payload = json.dumps(value, indent=2, allow_nan=False, ensure_ascii=False) + "\n"
    if path is None:
        sys.stdout.write(payload)
        return
    path = Path(path)
    _check_destination(path)
    fd, name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".partial", dir=path.parent)
    temporary = Path(name)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(payload)
        os.link(temporary, path)  # Exclusive publication; concurrent writers cannot overwrite.
    finally:
        temporary.unlink(missing_ok=True)


def parser():
    root = argparse.ArgumentParser(
        description="GSI-GapAOD research prototype. No WRF execution, downloads, or implicit thinning.")
    root.add_argument("--version", action="version", version=__version__)
    commands = root.add_subparsers(dest="command", required=True)
    prepare = commands.add_parser("prepare", help="Prepare native-grid AOD vectors using explicitly supplied sigma")
    prepare.add_argument("config", type=Path, help="JSON configuration; input paths are relative to this file")
    prepare.add_argument("output", type=Path, help="New observation NetCDF; must not already exist")
    prepare.add_argument("--report", type=Path)
    validate = commands.add_parser("validate", help="Validate a schema-2 synthetic or schema-3 real observation file")
    validate.add_argument("observations", type=Path)
    validate.add_argument("--report", type=Path)
    diagnose = commands.add_parser("diagnose", help="Partition GSI departure misfit by MAIAC availability, land/sea and AOD")
    diagnose.add_argument("observations", type=Path)
    diagnose.add_argument("diagnostics", type=Path, help="Directory containing pe*.grid_aod_*_01 and *_03")
    diagnose.add_argument("--report", type=Path)
    diagnose.add_argument("--coordinate-tolerance-deg", type=float, default=3e-5)
    diagnose.add_argument("--high-aod-threshold", type=float, default=0.5)
    diagnose.add_argument("--include-observations", action="store_true", help="Include potentially large source-order vectors")
    summarize = commands.add_parser("summarize", help="Pool compatible cycle reports on one source grid; never average cycle RMSEs")
    summarize.add_argument("reports", nargs="+", type=Path)
    summarize.add_argument("--report", type=Path)
    transfer = commands.add_parser("transfer", help="Create a new restart, copying only 15 supported GOCART aerosol fields")
    transfer.add_argument("background_restart", type=Path)
    transfer.add_argument("gsi_analysis", type=Path)
    transfer.add_argument("output", type=Path)
    transfer.add_argument("--report", type=Path)
    return root


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        _check_destination(args.report)
        if args.report is not None and hasattr(args, "output") and args.report.resolve() == args.output.resolve():
            raise ValueError("Data output and report destinations must differ")
        if args.command == "prepare":
            report = prepare_observations(args.config, args.output)
        elif args.command == "validate":
            report = validate_observations(args.observations)
        elif args.command == "diagnose":
            report = analyze_cycle(
                args.observations, args.diagnostics,
                coordinate_tolerance_deg=args.coordinate_tolerance_deg,
                high_aod_threshold=args.high_aod_threshold,
                include_observations=args.include_observations)
        elif args.command == "summarize":
            report = aggregate_reports([json.loads(path.read_text()) for path in args.reports])
        else:
            report = transfer_aerosols(args.background_restart, args.gsi_analysis, args.output)
        _report(report, args.report)
    except (ValueError, OSError, KeyError, TypeError) as error:
        print(f"gsi-gapaod: {error}", file=sys.stderr)
        return 2
    return 0
