#!/usr/bin/env python3
"""Stage an exact-hash DTC GSI 3.7 overlay and optionally relink it.

Never edits the supplied source/build. This is NOT a clean GSI bootstrap.
Only execute against a locally trusted CMake build: its linker recipe is code.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re
import shlex
import shutil
import subprocess

REPO = Path(__file__).resolve().parents[1]
ORDER = (
    "grid_aod_spectral.f90", "setupaod.f90", "radiance_mod.f90",
    "crtm_interface.f90", "read_grid_aod.f90", "read_aerosol.f90", "read_obs.F90",
)


def sha256(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def checked(path: Path, expected: str) -> bytes:
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f"SHA-256 mismatch: {path.name}")
    return data


def apply_exact_diff(original: str, patch: str) -> str:
    """Apply one unified diff, with exact context and no fuzz/offset search."""
    source = original.splitlines(keepends=True)
    lines = patch.splitlines(keepends=True)
    if len(lines) < 3 or not lines[0].startswith("--- a/") or not lines[1].startswith("+++ b/"):
        raise ValueError("Expected a single-file unified diff")
    output: list[str] = []
    cursor, index = 0, 2
    while index < len(lines):
        match = re.fullmatch(r"@@ -(\d+)(?:,(\d+))? \+(\d+)(?:,(\d+))? @@[^\n]*\n", lines[index])
        if not match:
            raise ValueError("Invalid diff hunk")
        old_start, old_count, _, new_count = match.groups()
        position = int(old_start) - 1 if int(old_start) else 0
        if position < cursor or position > len(source):
            raise ValueError("Invalid or overlapping hunk position")
        output.extend(source[cursor:position])
        cursor = position
        removed = added = 0
        index += 1
        while index < len(lines) and not lines[index].startswith("@@"):
            line = lines[index]
            if not line or line[0] not in " +-":
                raise ValueError("Unsupported patch record")
            tag, value = line[0], line[1:]
            if tag in " -":
                if cursor >= len(source) or source[cursor] != value:
                    raise ValueError("Patch context does not match exact baseline")
                cursor += 1
                removed += 1
            if tag in " +":
                output.append(value)
                added += 1
            index += 1
        if removed != int(old_count or 1) or added != int(new_count or 1):
            raise ValueError("Patch hunk length mismatch")
    output.extend(source[cursor:])
    return "".join(output)


def stage(source: Path, out: Path, repo: Path = REPO) -> dict:
    source, out, repo = source.resolve(), out.resolve(), repo.resolve()
    if out.exists():
        raise FileExistsError(f"Use a new empty output path: {out}")
    for protected in (source, repo):
        if out == protected or protected in out.parents:
            raise ValueError("Overlay output must be outside source and repository")
    manifest = json.loads((repo / "integration/manifest.json").read_text())
    # Complete verification before creating any staged files.
    generated = {}
    for name, expected in manifest["baseline_sha256"].items():
        original = checked(source / "src" / name, expected).decode()
        info = manifest["patches"][name]
        patch = checked(repo / info["path"], info["sha256"]).decode()
        value = apply_exact_diff(original, patch)
        if hashlib.sha256(value.encode()).hexdigest() != manifest["patched_sha256"][name]:
            raise ValueError(f"Patched source hash mismatch: {name}")
        generated[name] = value
    for rel, expected in manifest["upstream_guards"].items():
        checked(source / rel, expected)
    for name, info in manifest["additions"].items():
        generated[name] = checked(repo / info["path"], info["sha256"]).decode()
    out.mkdir(parents=True)
    for name, value in generated.items():
        (out / name).write_text(value)
    report = {
        "scope": manifest["scope"], "source_root": str(source),
        "source_hashes": {name: sha256(out / name) for name in ORDER},
        "baseline_sha256": manifest["baseline_sha256"],
        "crtm_version": manifest["crtm_version"], "build_executed": False,
        "scientific_validation_passed": False,
    }
    (out / "overlay_provenance.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


def link_recipe(build: Path, objects: list[Path], output: Path) -> list[str]:
    """Keep the trusted CMake dependency order, inserting explicit overrides."""
    command = shlex.split((build / "src/CMakeFiles/gsi.x.dir/link.txt").read_text())
    if not command or "gfortran" not in Path(command[0]).name:
        raise ValueError("Only the documented GNU Fortran toolchain is supported")
    if command.count("-o") != 1:
        raise ValueError("Ambiguous CMake output flag")
    command[command.index("-o") + 1] = str(output)
    locations = [i for i, arg in enumerate(command) if Path(arg).name == "libgsilib_shrd.a"]
    if not locations:
        raise ValueError("Expected DTC GSI static library layout")
    command[locations[0]:locations[0]] = [str(path) for path in objects]
    return command


def build_overlay(source: Path, build: Path, out: Path, report: dict,
                  netcdf_include: Path | None = None) -> dict:
    source, build, out = source.resolve(), build.resolve(), out.resolve()
    if out == build or build in out.parents:
        raise ValueError("Output must be outside the original CMake build")
    original_executable = build / "bin/gsi.x"
    protected = [original_executable, *sorted((build / "lib").glob("*.a")),
                 *sorted((build / "include").glob("*.mod"))]
    before = {str(path): sha256(path) for path in protected}
    objects = [(out / name).with_suffix(".o") for name in ORDER]
    link = link_recipe(build, objects, out / "gsi_gapaod.x")
    compiler = link[0]
    if netcdf_include is None:
        nf_config = shutil.which("nf-config")
        if not nf_config:
            raise ValueError("nf-config unavailable; supply --netcdf-include")
        netcdf_include = Path(subprocess.check_output([nf_config, "--includedir"], text=True).strip())
    flags = [compiler, "-c", "-O2", "-g", "-fcheck=bounds", "-fbacktrace",
             "-fconvert=big-endian", "-fopenmp", "-ffree-line-length-none",
             "-I" + str(out), "-J" + str(out), "-I" + str(build / "include"),
             "-I" + str(build / "include/wrf"), "-I" + str(netcdf_include),
             "-I" + str(source / "src"), "-D_REAL8_", "-fallow-argument-mismatch"]
    report.update(compiler_version=subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
                  compile_commands=[], link_command=link)
    try:
        with (out / "compile.log").open("x") as log:
            for name, obj in zip(ORDER, objects):
                command = flags + [str(out / name), "-o", str(obj)]
                report["compile_commands"].append(command)
                subprocess.run(command, cwd=out, stdout=log, stderr=subprocess.STDOUT,
                               check=True, timeout=180)
            subprocess.run(link, cwd=build / "src", stdout=log, stderr=subprocess.STDOUT,
                           check=True, timeout=180)
        report.update(build_executed=True, executable_sha256=sha256(out / "gsi_gapaod.x"))
    finally:
        unchanged = all(sha256(Path(path)) == digest for path, digest in before.items())
        report["original_build_unchanged"] = unchanged
        report["original_build_hashes"] = before
        (out / "overlay_provenance.json").write_text(json.dumps(report, indent=2) + "\n")
        if not unchanged:
            raise RuntimeError("Original build changed during isolated relink")
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path, help="DTC comGSIv3.7_EnKFv1.3 source root")
    parser.add_argument("--output", required=True, type=Path, help="New directory outside source/build/repository")
    parser.add_argument("--build", type=Path, help="Opt-in: trusted existing CMake GSI build to relink")
    parser.add_argument("--netcdf-include", type=Path)
    parser.add_argument("--optics-coeff-dir", type=Path,
                        help="Opt-in: compile/run the synthetic 550 nm derivative test with these CRTM coefficients")
    args = parser.parse_args()
    if args.optics_coeff_dir and not args.build:
        parser.error("--optics-coeff-dir requires --build")
    if args.build and (args.output.resolve() == args.build.resolve() or args.build.resolve() in args.output.resolve().parents):
        parser.error("Output must not be inside original build")
    report = stage(args.source, args.output)
    if args.build:
        report = build_overlay(args.source, args.build, args.output, report, args.netcdf_include)
    if args.optics_coeff_dir:
        test_optics(args.build.resolve(), args.output.resolve(), args.optics_coeff_dir.resolve(), report)
    print(json.dumps({key: report[key] for key in ("scope", "build_executed", "scientific_validation_passed")}, indent=2))
    print("Local provenance:", args.output.resolve() / "overlay_provenance.json")


def test_optics(build: Path, out: Path, coefficients: Path, report: dict) -> None:
    """Run bounded synthetic mapper+CRTM checks; no observations or model run."""
    manifest = json.loads((REPO / "integration/manifest.json").read_text())
    entry = manifest["optional_tests"]["test_gocart_550_k.f90"]
    source = out / "test_gocart_550_k.f90"
    source.write_bytes(checked(REPO / entry["path"], entry["sha256"]))
    obj, executable = source.with_suffix(".o"), out / "test_gocart_550_k"
    link = link_recipe(build, [obj, out / "grid_aod_spectral.o"], executable)
    link = [token for token in link if Path(token).name not in ("gsimain.f90.o", "gsimod.F90.o")]
    compile_command = [link[0], "-c", "-O0", "-g", "-fcheck=all", "-fconvert=big-endian",
                       "-I" + str(out), "-J" + str(out), "-I" + str(build / "include"),
                       str(source), "-o", str(obj)]
    with (out / "optics_compile.log").open("x") as log:
        subprocess.run(compile_command, cwd=out, stdout=log, stderr=subprocess.STDOUT, check=True, timeout=180)
        subprocess.run(link, cwd=build / "src", stdout=log, stderr=subprocess.STDOUT, check=True, timeout=180)
    with (out / "optics_test.log").open("x") as log:
        subprocess.run([str(executable), str(coefficients)], cwd=out, stdout=log,
                       stderr=subprocess.STDOUT, check=True, timeout=60)
    text = (out / "optics_test.log").read_text()
    if "GOCART_550_15_SPECIES_FINITE_DIFFERENCE_AND_RESTORE_PASS" not in text:
        raise RuntimeError("No positive optical test completion marker")
    error = float(re.search(r"MAX_RELERR=\s*([-+0-9.EeDd]+)", text)[1].replace("D", "E"))
    report["optics_test"] = {"synthetic_only": True, "passed": True,
                             "max_relative_error": error,
                             "source_sha256": sha256(source), "executable_sha256": sha256(executable),
                             "compile_command": compile_command, "link_command": link}
    (out / "overlay_provenance.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
