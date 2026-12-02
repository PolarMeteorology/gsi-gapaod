"""Fail-closed aerosol-only transfer for the tested GOCART field layout.

This is a file-level contract check, not a forecast integration test, and does
not certify other WRF chemistry options or WRF versions.
"""
from __future__ import annotations

import json
import os
from pathlib import Path
import shutil
import tempfile

import netCDF4 as nc
import numpy as np

from .observations import sha256

SPECIES = ("sulf", "BC1", "BC2", "OC1", "OC2", "DUST_1", "DUST_2", "DUST_3",
           "DUST_4", "DUST_5", "SEAS_1", "SEAS_2", "SEAS_3", "SEAS_4", "P25")


def _same_array(a, b):
    # Raw byte equality preserves fill values and NaN bit patterns as well.
    return a.dtype == b.dtype and a.shape == b.shape and a.tobytes() == b.tobytes()


def _same_attributes(a, b):
    return set(a.ncattrs()) == set(b.ncattrs()) and all(
        _same_array(np.asarray(a.getncattr(key)), np.asarray(b.getncattr(key)))
        for key in a.ncattrs())


def _chunks(variable):
    # WRF chemistry arrays are 4-D with singleton Time. Iterate along the
    # vertical/second axis to avoid loading another complete restart in RAM.
    if variable.ndim >= 3:
        for first in range(variable.shape[0]):
            for second in range(variable.shape[1]):
                yield (first, second) + (slice(None),) * (variable.ndim - 2)
    elif variable.ndim:
        for first in range(variable.shape[0]):
            yield (first,) + (slice(None),) * (variable.ndim - 1)
    else:
        yield ()


def _equal_variables(a, b):
    return (a.dimensions == b.dimensions and a.dtype == b.dtype and a.shape == b.shape
            and all(_same_array(np.asarray(a[key]), np.asarray(b[key])) for key in _chunks(a)))


def _aerosol_valid(variable):
    if variable.dtype.kind != "f" or any(name in variable.ncattrs() for name in ("scale_factor", "add_offset")):
        raise ValueError(f"{variable.name}: only unpacked floating-point aerosol fields supported")
    for key in _chunks(variable):
        values = np.ma.asarray(variable[key])
        if np.ma.getmaskarray(values).any() or not np.isfinite(values).all() or np.any(values < 0):
            raise ValueError(f"{variable.name}: aerosol values must be finite, unmasked and nonnegative")
        # Raw comparison datasets disable masks. Reject explicit fill/missing
        # markers even when the default marker happens to be finite/positive.
        markers = [variable.getncattr(name) for name in ("_FillValue", "missing_value") if name in variable.ncattrs()]
        markers.append(nc.default_fillvals.get(variable.dtype.str[1:]))
        for marker in markers:
            if marker is not None and np.isin(values, np.asarray(marker)).any():
                raise ValueError(f"{variable.name}: contains fill/missing marker")


def transfer_aerosols(background_restart: str | Path, gsi_analysis: str | Path,
                      output: str | Path, report_path: str | Path | None = None) -> dict:
    """Copy a pristine restart and update only the fixed 15 GOCART aerosol fields.

    Time, shared grid coordinates, dimensions, field dtypes and units must
    agree. Met fields in GSI's wrf_inout are intentionally not copied. Existing
    outputs/reports are never overwritten; invalid transfers are not published.
    """
    background_restart, gsi_analysis, output = map(Path, (background_restart, gsi_analysis, output))
    if output.exists() or output.is_symlink():
        raise FileExistsError(output)
    if report_path is not None:
        report_path = Path(report_path)
        if report_path.exists() or report_path.is_symlink():
            raise FileExistsError(report_path)
        if not report_path.parent.is_dir():
            raise FileNotFoundError(report_path.parent)
        if report_path.resolve() == output.resolve():
            raise ValueError("Report and restart destinations must differ")
    if not output.parent.is_dir():
        raise FileNotFoundError(output.parent)
    hashes = {str(path): sha256(path) for path in (background_restart, gsi_analysis)}
    fd, name = tempfile.mkstemp(prefix=f".{output.name}.", suffix=".partial", dir=output.parent)
    os.close(fd)
    temporary = Path(name)
    report_temporary = None
    try:
        # Validate before copying potentially large files.
        with nc.Dataset(background_restart) as prior, nc.Dataset(gsi_analysis) as analysis:
            for dataset in (prior, analysis):
                dataset.set_auto_maskandscale(False)
            if "Times" not in prior.variables or "Times" not in analysis.variables or not _equal_variables(prior["Times"], analysis["Times"]):
                raise ValueError("Restart and analysis must have identical explicit Times")
            coordinate_checks = []
            for field in ("XLAT", "XLONG"):
                if field not in prior.variables or field not in analysis.variables:
                    raise ValueError(f"Both files must supply {field} to establish grid identity")
                if not _equal_variables(prior[field], analysis[field]):
                    raise ValueError(f"Restart/analysis {field} differ")
                coordinate_checks.append(field)
            for field in SPECIES:
                if field not in prior.variables or field not in analysis.variables:
                    raise ValueError(f"Missing aerosol variable {field}")
                p, a = prior[field], analysis[field]
                if p.dimensions != a.dimensions or p.shape != a.shape or p.dtype != a.dtype:
                    raise ValueError(f"{field}: restart/analysis shape, dimension order or dtype mismatch")
                if not getattr(p, "units", "") or getattr(p, "units", None) != getattr(a, "units", None):
                    raise ValueError(f"{field}: restart/analysis units mismatch")
                _aerosol_valid(p)
                _aerosol_valid(a)
        shutil.copy2(background_restart, temporary)
        with nc.Dataset(gsi_analysis) as analysis, nc.Dataset(temporary, "r+") as result:
            analysis.set_auto_maskandscale(False)
            result.set_auto_maskandscale(False)
            for field in SPECIES:
                for key in _chunks(analysis[field]):
                    result[field][key] = analysis[field][key]
        changed = []
        with nc.Dataset(background_restart) as prior, nc.Dataset(gsi_analysis) as analysis, nc.Dataset(temporary) as result:
            for dataset in (prior, analysis, result):
                dataset.set_auto_maskandscale(False)
            if not _same_attributes(prior, result) or set(prior.variables) != set(result.variables):
                raise ValueError("Unexpected restart metadata/variable change")
            if set(prior.dimensions) != set(result.dimensions) or any(
                len(prior.dimensions[k]) != len(result.dimensions[k]) or prior.dimensions[k].isunlimited() != result.dimensions[k].isunlimited()
                for k in prior.dimensions):
                raise ValueError("Restart dimensions changed")
            for field in prior.variables:
                if not _same_attributes(prior[field], result[field]):
                    raise ValueError(f"Restart variable attributes changed: {field}")
                equal = _equal_variables(prior[field], result[field])
                if not equal:
                    changed.append(field)
                if field not in SPECIES and not equal:
                    raise ValueError(f"Non-aerosol restart field changed: {field}")
                if field in SPECIES:
                    _aerosol_valid(result[field])
                    if not _equal_variables(analysis[field], result[field]):
                        raise ValueError(f"Analysis not transferred exactly: {field}")
        if any(sha256(path) != digest for path, digest in hashes.items()):
            raise ValueError("Input changed during transfer")
        report = {"passed": True, "non_aerosol_restart_exact": True,
                  "aerosol_analysis_exact": True, "input_files_unchanged": True,
                  "changed_variables": changed, "allowed_aerosol_variables": list(SPECIES),
                  "checked_grid_coordinates": coordinate_checks,
                  "background_restart_sha256": hashes[str(background_restart)],
                  "gsi_analysis_sha256": hashes[str(gsi_analysis)],
                  "output_sha256": sha256(temporary), "forecast_integration_tested": False,
                  "scope": "File-level GOCART layout contract; no WRF version compatibility certification"}
        if report_path is not None:
            payload = json.dumps(report, indent=2, allow_nan=False) + "\n"
            fd, name = tempfile.mkstemp(prefix=f".{report_path.name}.", suffix=".partial", dir=report_path.parent)
            report_temporary = Path(name)
            with os.fdopen(fd, "w", encoding="utf-8") as handle:
                handle.write(payload)
        os.link(temporary, output)
        if report_path is not None:
            # Each publication is atomic/no-clobber, but two paths are not a
            # filesystem transaction. If this fails, keep the valid new restart
            # rather than deleting data a consumer may already have opened.
            os.link(report_temporary, report_path)
        return report
    finally:
        temporary.unlink(missing_ok=True)
        if report_temporary is not None:
            report_temporary.unlink(missing_ok=True)
