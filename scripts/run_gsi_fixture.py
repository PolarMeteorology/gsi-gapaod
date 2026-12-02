#!/usr/bin/env python3
"""Stage/optionally run a bounded synthetic GSI integration test, never WRF.

Requires separately obtained DTC June 2012 tutorial input and CRTM coefficients.
All source inputs are verified against locally recorded historical hashes.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import re
import signal
import subprocess
import sys

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "integration/tests"))
sys.path.insert(0, str(REPO / "src"))
from fixture_support import input_map, sha256, stage
from product_aod_fixture import write_fixture
from verify_product_fixture import verify


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--background", type=Path, required=True)
    parser.add_argument("--coeff-dir", type=Path, required=True)
    parser.add_argument("--tau-dir", type=Path, required=True,
                        help="Verified official CRTM 2.3 ODAS Big_Endian MODIS TauCoeff directory")
    parser.add_argument("--gsi-exe", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True, help="New isolated directory")
    parser.add_argument("--product", choices=("cams", "maiac", "cf_rf_oi"), default="cf_rf_oi")
    parser.add_argument("--sigma-scale", type=float, default=1.)
    parser.add_argument("--run", action="store_true", help="Opt in to at most 600 seconds of 4-MPI GSI")
    parser.add_argument("--mpirun", default="mpirun")
    parser.add_argument("--invalid-case", choices=("real_gate", "source_mismatch", "wavelength", "units", "packed", "floating_qc", "unsigned", "pilot_flag"))
    args = parser.parse_args()
    for name in ("source", "background", "coeff_dir", "tau_dir", "gsi_exe", "output"):
        setattr(args, name, getattr(args, name).resolve())
    for protected in (REPO, args.source, args.coeff_dir, args.tau_dir, args.background.parent):
        if args.output == protected or protected in args.output.parents:
            parser.error("Output must be outside repository and original input directories")
    if args.output.exists():
        raise FileExistsError(args.output)
    external = json.loads((REPO / "integration/tests/external-inputs.json").read_text())
    files = input_map(args.source, args.background, args.coeff_dir, args.tau_dir, args.gsi_exe)
    files["template"] = args.source / "ush/comgsi_namelist_chem.sh"
    for name, expected in external["fixture_inputs_sha256"].items():
        if sha256(files[name]) != expected:
            raise ValueError(f"Fixture input hash mismatch: {name}; do not silently substitute versions")
    manifest = stage(args.output, args.source, args.background, args.coeff_dir, args.tau_dir, args.gsi_exe)
    expected = write_fixture(args.output / "grid_aod.nc", args.background, args.product,
                             args.sigma_scale, args.invalid_case, wavelength_nm=550.)
    nml = (args.output / "gsiparm.anl").read_text()
    block = f"OBS_INPUT::\n grid_aod.nc grid_aod {args.product} v.modis_terra 1.0 0 0\n::"
    nml, count = re.subn(r"(?m)^OBS_INPUT::.*?^::", block, nml, count=1, flags=re.S)
    if count != 1:
        raise ValueError("Unexpected tutorial input block")
    (args.output / "gsiparm.anl").write_text(nml)
    manifest["gsiparm.anl"] = {"sha256": sha256(args.output / "gsiparm.anl")}
    manifest["grid_aod.nc"] = {"source": str(args.output / "grid_aod.nc"),
                               "sha256": sha256(args.output / "grid_aod.nc"), "synthetic_test": True}
    (args.output / "inputs.json").write_text(json.dumps(manifest, indent=2) + "\n")
    (args.output / "synthetic_expectations.json").write_text(json.dumps(expected, indent=2) + "\n")
    if not args.run:
        print("Staged synthetic fixture only:", args.output)
        return
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    command = [args.mpirun, "-np", "4", "./gsi.x"]
    with (args.output / "stdout.log").open("x") as log:
        process = subprocess.Popen(command, cwd=args.output, env=env,
                                   stdout=log, stderr=subprocess.STDOUT, start_new_session=True)
        try:
            code = process.wait(timeout=600)
            timed_out = False
        except subprocess.TimeoutExpired:
            os.killpg(process.pid, signal.SIGTERM)
            try:
                process.wait(timeout=10)
            except subprocess.TimeoutExpired:
                os.killpg(process.pid, signal.SIGKILL)
                process.wait()
            code, timed_out = process.returncode, True
    status = {"returncode": code, "timeout": timed_out, "synthetic_test_only": True,
              "scientific_validation_passed": False, "product": args.product,
              "expected_failure": bool(args.invalid_case),
              "source_hashes_unchanged": all(sha256(Path(v["source"])) == v["sha256"]
                                               for v in manifest.values() if "source" in v),
              "background_changed": sha256(args.output / "wrf_inout") != manifest["wrf_inout"]["sha256"]}
    (args.output / "execution.json").write_text(json.dumps(status, indent=2) + "\n")
    if not status["source_hashes_unchanged"]:
        raise RuntimeError("A source input changed")
    if args.invalid_case:
        messages = {"real_gate": "Schema 2 requires explicit synthetic data",
                    "source_mismatch": "grid_aod product identity mismatch",
                    "wavelength": "Only monochromatic 550 nm supported",
                    "units": "AOD variable units mismatch",
                    "packed": "Packed AOD vectors are unsupported",
                    "floating_qc": "QC and date vectors require signed integer storage",
                    "unsigned": "Unsigned reinterpretation is unsupported",
                    "pilot_flag": "Synthetic schema cannot claim real-data pilot status"}
        if timed_out or code == 0 or messages[args.invalid_case] not in (args.output / "stdout.log").read_text():
            raise RuntimeError("Expected metadata rejection was not demonstrated")
        status["expected_rejection_verified"] = True
        (args.output / "verification.json").write_text(json.dumps(status, indent=2) + "\n")
        print(json.dumps(status, indent=2))
        return
    report = verify(args.output)
    (args.output / "verification.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"synthetic_test_only": True,
                      "reader_counts": report["reader_counts"],
                      "roundtrip_passed": report["source_time_value_external_sigma_roundtrip_passed"],
                      "scientific_validation_passed": False}, indent=2))


if __name__ == "__main__":
    main()
