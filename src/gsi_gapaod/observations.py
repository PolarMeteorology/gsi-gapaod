"""Portable, explicit preparation of gridded AOD observation vectors.

No uncertainty is estimated here. Supplied per-pixel standard deviations are
copied unchanged; a dense diagonal R is an assumption, not independent data.
"""
from __future__ import annotations

from datetime import datetime
import hashlib
import json
import os
from pathlib import Path
import tempfile
from typing import Mapping

import netCDF4 as nc
import numpy as np

DISPLAY_NAMES = {"cams": "CAMS", "maiac": "MAIAC", "cf_rf_oi": "Gap-Filled AOD"}
TIME_REPRESENTATIONS = {"instantaneous_utc", "daily_composite_representative_12utc"}
UNITS = {"latitude": "degrees_north", "longitude": "degrees_east", "aod": "1",
         "error_stddev": "1",
         "seconds_utc": "seconds since 00:00:00 UTC on date_yyyymmdd"}
REQUIRED = tuple(UNITS) + ("date_yyyymmdd", "qc")
LEGACY_ERROR_MODEL = "non2012_calibrated_candidate_diagonal_R"
SPATIAL_POLICY = "full_native_land_sea_no_thinning"


def sha256(path: str | Path) -> str:
    with Path(path).open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def _array(variable, indexers: Mapping | None = None):
    """Select named extra dimensions; never silently use the first time slice."""
    indexers = indexers or {}
    if set(indexers) - set(variable.dimensions):
        raise ValueError(f"Unknown index dimensions for {variable.name}")
    key = tuple(indexers.get(dim, slice(None)) for dim in variable.dimensions)
    for value in indexers.values():
        if not isinstance(value, int) or isinstance(value, bool) or value < 0:
            raise ValueError("Dimension indexers must be nonnegative integers")
    values = np.ma.asarray(variable[key])
    if values.dtype.kind not in "fiu":
        raise ValueError(f"{variable.name} must be numeric")
    return np.asarray(values.astype("f8").filled(np.nan))


def _read(dataset, field: str, config: Mapping):
    if field not in dataset.variables:
        raise ValueError(f"Missing source variable {field!r}")
    return _array(dataset[field], config.get("field_indexers", {}).get(field))


def _remaining_dimensions(variable, config):
    indexed = config.get("field_indexers", {}).get(variable.name, {})
    return tuple(name for name in variable.dimensions if name not in indexed)


def _date(value) -> int:
    # Reject floats rather than silently truncating a date.
    if isinstance(value, bool) or not str(value).isdigit() or len(str(value)) != 8:
        raise ValueError("date_yyyymmdd must be an eight-digit calendar date")
    parsed = datetime.strptime(str(value), "%Y%m%d")
    if not 1900 <= parsed.year <= 2100:
        raise ValueError("The pinned reader accepts dates in 1900–2100")
    return int(value)


def _require_units(variable, accepted: set[str]):
    if getattr(variable, "units", None) not in accepted:
        raise ValueError(f"{variable.name}: explicit units must be one of {sorted(accepted)}")


def validate_observations(path: str | Path) -> dict:
    """Check the vector contract, including every datum and supplied uncertainty.

    Schema 2 means a synthetic fixture; schema 3 means exploratory real data.
    Metadata compatibility is not a claim that GSI has been executed.
    """
    with nc.Dataset(path) as dataset:
        version = getattr(dataset, "schema_version", None)
        if version not in (2, 3):
            raise ValueError("Requires schema_version=2 (synthetic) or 3 (real pilot)")
        product = getattr(dataset, "source_product", None)
        if product not in DISPLAY_NAMES:
            raise ValueError("Unsupported source_product")
        synthetic = getattr(dataset, "synthetic_test", None)
        pilot = getattr(dataset, "exploratory_real_data_pilot", None)
        if synthetic not in (0, 1):
            raise ValueError("synthetic_test must be explicitly 0 or 1")
        if bool(synthetic) != (version == 2):
            raise ValueError("Schema 2 is synthetic only; schema 3 is real-pilot only")
        if (version == 2 and pilot not in (None, 0)) or (version == 3 and pilot != 1):
            raise ValueError("Schema 2 permits absent/zero pilot flag; real schema 3 requires pilot=1")
        if getattr(dataset, "wavelength_nm", None) != 550.0:
            raise ValueError("Only the tested 550 nm contract is supported")
        representation = getattr(dataset, "time_representation", None)
        if representation not in TIME_REPRESENTATIONS:
            raise ValueError("Unknown time representation")
        if (synthetic or product == "cams") and representation != "instantaneous_utc":
            raise ValueError("CAMS requires verified instantaneous UTC valid time")
        if not synthetic and product != "cams" and representation != "daily_composite_representative_12utc":
            raise ValueError("This prototype's MAIAC/Gap-Filled adapter is daily-composite only")
        error_model = getattr(dataset, "error_model", "")
        if not isinstance(error_model, str) or not error_model.strip():
            raise ValueError("An explicit supplied-sigma error_model is required")
        if synthetic and error_model != "synthetic_known_sigma":
            raise ValueError("Synthetic fixtures require synthetic_known_sigma")
        expected_spatial = "independent_synthetic_points" if synthetic else SPATIAL_POLICY
        if getattr(dataset, "spatial_handling", None) != expected_spatial:
            raise ValueError("This adapter does not implement thinning or superobbing")
        if "observation" not in dataset.dimensions:
            raise ValueError("Missing observation dimension")
        count = len(dataset.dimensions["observation"])
        if not 0 < count <= 1_000_000:
            raise ValueError("The pinned reader accepts 1–1,000,000 observations per file")
        arrays = {}
        for name in REQUIRED:
            if name not in dataset.variables:
                raise ValueError(f"Missing required vector {name}")
            variable = dataset[name]
            if variable.dimensions != ("observation",):
                raise ValueError(f"{name} must be a one-dimensional observation vector")
            if not isinstance(variable.datatype, np.dtype):
                raise ValueError(f"{name} must use primitive numeric storage, not enum/compound/VLEN")
            if name in UNITS and (variable.dtype.kind != "f" or variable.dtype.itemsize not in (4, 8)):
                raise ValueError(f"{name} must have float32 or float64 storage")
            if name in ("date_yyyymmdd", "qc") and variable.dtype.kind != "i":
                raise ValueError(f"{name} must have signed integer storage")
            if any(attribute in variable.ncattrs() for attribute in ("scale_factor", "add_offset", "_Unsigned")):
                raise ValueError(f"{name}: packed or reinterpreted observation storage is unsupported; materialize decoded values first")
            values = np.ma.asarray(variable[:])
            if np.ma.getmaskarray(values).any() or not np.isfinite(values).all():
                raise ValueError(f"{name} has missing/nonfinite observations")
            if name in UNITS and getattr(variable, "units", None) != UNITS[name]:
                raise ValueError(f"{name} units mismatch")
            arrays[name] = np.asarray(values)
        if np.any(abs(arrays["latitude"]) > 90) or np.any(abs(arrays["longitude"]) > 180):
            raise ValueError("Coordinates outside supported latitude/longitude ranges")
        if np.any(arrays["aod"] < 0) or np.any(arrays["error_stddev"] <= 0):
            raise ValueError("AOD must be nonnegative and every supplied sigma positive")
        if np.any(arrays["seconds_utc"] < 0) or np.any(arrays["seconds_utc"] >= 86400):
            raise ValueError("seconds_utc outside [0,86400)")
        if representation.startswith("daily_") and np.any(arrays["seconds_utc"] != 43200):
            raise ValueError("The representative daily-composite time must be 12 UTC")
        for date in np.unique(arrays["date_yyyymmdd"]):
            _date(int(date))
        if np.any(arrays["qc"] != 0):
            raise ValueError("Prepared files contain accepted observations only: qc must be zero")
        if "native_flat_index" in dataset.variables:
            variable = dataset["native_flat_index"]
            if variable.dimensions != ("observation",) or variable.dtype.kind not in "iu":
                raise ValueError("native_flat_index must be an integer observation vector")
            values = np.ma.asarray(variable[:])
            if np.ma.getmaskarray(values).any() or np.any(values < 0) or len(np.unique(values)) != count:
                raise ValueError("Invalid or duplicated native_flat_index")
        return {"valid": True, "schema_version": int(version), "product": product,
                "display_name": DISPLAY_NAMES[product], "observations": count,
                "synthetic_test": bool(synthetic), "time_representation": representation,
                "supplied_sigma_positive_finite": True,
                "legacy_real_reader_metadata_compatible": not synthetic and error_model == LEGACY_ERROR_MODEL,
                "synthetic_reader_metadata_compatible": bool(synthetic),
                "gsi_execution_verified": False,
                "error_covariance_assumption": "diagonal; spatial independence not established"}


def prepare_observations(config: Mapping | str | Path, output: str | Path) -> dict:
    """Prepare all eligible pixels, with explicit QC/extent selection but no thinning.

    Source AOD and sigma units must be '1'. 1-D latitude/longitude axes are
    meshed; alternatively provide same-shaped 2-D coordinates. Named indexers
    select extra dimensions. Invalid AOD is omitted and counted. Invalid sigma
    for an eligible AOD pixel is a hard error, never silently discarded.
    """
    if isinstance(config, (str, Path)):
        config_path = Path(config)
        config = json.loads(config_path.read_text())
        # Relative data paths are relative to the config, not shell cwd.
        config = dict(config)
        for key in ("source_file", "sigma_file"):
            if key in config and not Path(config[key]).is_absolute():
                config[key] = str(config_path.parent / config[key])
    config = dict(config)
    required = {"source_file", "latitude_field", "longitude_field", "aod_field", "sigma_field",
                "product", "date_yyyymmdd", "time_representation", "error_model", "synthetic_test"}
    missing = required - set(config)
    if missing:
        raise ValueError(f"Missing preparation settings: {sorted(missing)}")
    allowed = required | {"sigma_file", "field_indexers", "seconds_field", "seconds_utc",
                          "metadata_fields", "qc_field", "qc_accepted_values", "bbox", "wavelength_nm"}
    if set(config) - allowed:
        raise ValueError(f"Unknown settings (no silent thinning/options): {sorted(set(config) - allowed)}")
    if config.get("wavelength_nm", 550) != 550:
        raise ValueError("Only wavelength_nm=550 is supported")
    product = config["product"]
    if product not in DISPLAY_NAMES:
        raise ValueError("Use stable product keys cams, maiac, or cf_rf_oi")
    if config["synthetic_test"] not in (0, 1, False, True):
        raise ValueError("synthetic_test must be explicitly true or false")
    date = _date(config["date_yyyymmdd"])
    output = Path(output)
    if output.exists() or output.is_symlink():
        raise FileExistsError(output)
    source = Path(config["source_file"])
    sigma_source = Path(config.get("sigma_file", source))
    digests = {str(path): sha256(path) for path in {source, sigma_source}}
    with nc.Dataset(source) as dataset, nc.Dataset(sigma_source) as errors:
        latitude = _read(dataset, config["latitude_field"], config)
        longitude = _read(dataset, config["longitude_field"], config)
        _require_units(dataset[config["latitude_field"]], {"degrees_north"})
        _require_units(dataset[config["longitude_field"]], {"degrees_east"})
        lat_dims = _remaining_dimensions(dataset[config["latitude_field"]], config)
        lon_dims = _remaining_dimensions(dataset[config["longitude_field"]], config)
        if latitude.ndim == longitude.ndim == 1:
            if lat_dims == lon_dims:
                raise ValueError("One-dimensional coordinate axes must have distinct dimensions")
            grid_dims = lat_dims + lon_dims
            longitude, latitude = np.meshgrid(longitude, latitude)
        else:
            if lat_dims != lon_dims:
                raise ValueError("Two-dimensional coordinate dimension orders differ")
            grid_dims = lat_dims
        if latitude.ndim != 2 or latitude.shape != longitude.shape:
            raise ValueError("Coordinates must be 1-D axes or matching 2-D grids")
        aod = _read(dataset, config["aod_field"], config)
        sigma = _read(errors, config["sigma_field"], config)
        if _remaining_dimensions(dataset[config["aod_field"]], config) != grid_dims or _remaining_dimensions(errors[config["sigma_field"]], config) != grid_dims:
            raise ValueError("AOD/sigma dimension names and order must match coordinate grid")
        _require_units(dataset[config["aod_field"]], {"1"})
        _require_units(errors[config["sigma_field"]], {"1"})
        if aod.shape != latitude.shape or sigma.shape != aod.shape:
            raise ValueError("Selected AOD/sigma must match the coordinate grid, without implicit broadcasting")
        if not np.isfinite(latitude).all() or not np.isfinite(longitude).all():
            raise ValueError("Missing or nonfinite source coordinates")
        if (abs(latitude) > 90).any() or (abs(longitude) > 180).any():
            raise ValueError("Normalize source coordinates explicitly; expected longitude -180..180")
        # A separate sigma file must expose the same coordinates. Shape alone
        # cannot establish that uncertainties belong to the same source pixels.
        if sigma_source.resolve() != source.resolve():
            slat = _read(errors, config["latitude_field"], config)
            slon = _read(errors, config["longitude_field"], config)
            if slat.ndim == slon.ndim == 1:
                slon, slat = np.meshgrid(slon, slat)
            if not np.array_equal(slat, latitude) or not np.array_equal(slon, longitude):
                raise ValueError("Separate sigma grid coordinates do not match AOD coordinates exactly")
        valid_aod = np.isfinite(aod) & (aod >= 0)
        selected = valid_aod.copy()
        counts = {"source_pixels": int(aod.size), "invalid_aod_pixels": int((~valid_aod).sum())}
        if "qc_field" in config:
            if "qc_accepted_values" not in config or not config["qc_accepted_values"]:
                raise ValueError("Explicit nonempty qc_accepted_values are required with qc_field")
            source_qc = _read(dataset, config["qc_field"], config)
            if source_qc.shape != aod.shape:
                raise ValueError("QC shape mismatch")
            accepted = np.isin(source_qc, config["qc_accepted_values"])
            counts["qc_rejected_valid_aod"] = int((selected & ~accepted).sum())
            selected &= accepted
        else:
            source_qc = None
            counts["qc_rejected_valid_aod"] = 0
        if "bbox" in config:
            west, south, east, north = map(float, config["bbox"])
            if not (-180 <= west <= east <= 180 and -90 <= south <= north <= 90):
                raise ValueError("bbox must be west,south,east,north without antimeridian crossing")
            extent = (longitude >= west) & (longitude <= east) & (latitude >= south) & (latitude <= north)
            counts["outside_bbox_valid_qc"] = int((selected & ~extent).sum())
            selected &= extent
        else:
            counts["outside_bbox_valid_qc"] = 0
        if np.any(selected & (~np.isfinite(sigma) | (sigma <= 0))):
            raise ValueError("Eligible AOD has invalid supplied sigma; no pixels silently dropped")
        flat = np.flatnonzero(selected)
        if not 0 < len(flat) <= 1_000_000:
            raise ValueError("Selected pixel count outside reader limit [1,1000000]; do not silently thin")
        if "seconds_field" in config:
            if "seconds_utc" in config:
                raise ValueError("Choose seconds_field or seconds_utc, not both")
            seconds = _read(dataset, config["seconds_field"], config)
            _require_units(dataset[config["seconds_field"]], {UNITS["seconds_utc"]})
            if seconds.shape != aod.shape:
                raise ValueError("seconds_field shape mismatch")
        elif "seconds_utc" in config:
            seconds = np.full(aod.shape, float(config["seconds_utc"]))
        else:
            raise ValueError("Explicit seconds_utc or seconds_field is required")
        vectors = {"latitude": latitude.ravel()[flat], "longitude": longitude.ravel()[flat],
                   "aod": aod.ravel()[flat], "error_stddev": sigma.ravel()[flat],
                   "seconds_utc": seconds.ravel()[flat],
                   "date_yyyymmdd": np.full(len(flat), date, dtype="i4"),
                   "qc": np.zeros(len(flat), dtype="i4"), "native_flat_index": flat.astype("i8")}
        if source_qc is not None:
            vectors["source_qc"] = source_qc.ravel()[flat]
        for dest_name, source_name in config.get("metadata_fields", {}).items():
            if dest_name in vectors:
                raise ValueError(f"Metadata cannot overwrite required vector {dest_name}")
            values = _read(dataset, source_name, config)
            if values.shape != aod.shape or not np.isfinite(values.ravel()[flat]).all():
                raise ValueError(f"Metadata {source_name} missing or shape mismatch")
            if dest_name in ("maiac_available", "nearest_wrf_land", "outside_marginal_calibration_range"):
                if not np.isin(values.ravel()[flat], [0, 1]).all():
                    raise ValueError(f"{dest_name} must be explicit 0/1 flags")
                vectors[dest_name] = values.ravel()[flat].astype("i1")
            else:
                vectors[dest_name] = values.ravel()[flat]
    attrs = {"schema_version": 2 if config["synthetic_test"] else 3, "synthetic_test": int(config["synthetic_test"]),
             "exploratory_real_data_pilot": 1 - int(config["synthetic_test"]),
             "source_product": product, "source_display_name": DISPLAY_NAMES[product],
             "source_field": config["aod_field"], "source_sha256": digests[str(source)],
             "sigma_source_sha256": digests[str(sigma_source)], "wavelength_nm": 550.0,
             "time_representation": config["time_representation"], "error_model": config["error_model"],
             "spatial_handling": "independent_synthetic_points" if config["synthetic_test"] else SPATIAL_POLICY,
             "scientific_validation_passed": 0,
             "spatial_subset_note": "All valid quality-accepted source pixels in optional bbox; no thinning/resampling. GSI interpolation-interior selection remains the caller's responsibility.",
             "uncertainty_note": "Supplied per-pixel standard deviations copied unchanged. Dense diagonal R does not establish independent errors or ocean/gap applicability.",
             "time_note": "Representative composite time is not a physical satellite overpass time." if config["time_representation"].startswith("daily_") else "UTC valid time explicitly supplied by caller.",
             "preparation_selection_counts_json": json.dumps(counts, sort_keys=True)}
    if not output.parent.is_dir():
        raise FileNotFoundError(output.parent)
    fd, temporary = tempfile.mkstemp(prefix=f".{output.name}.", suffix=".partial", dir=output.parent)
    os.close(fd)
    temporary = Path(temporary)
    try:
        with nc.Dataset(temporary, "w") as dataset:
            dataset.setncatts(attrs)
            dataset.createDimension("observation", len(flat))
            for name, values in vectors.items():
                variable = dataset.createVariable(name, values.dtype, ("observation",), zlib=True, complevel=2)
                variable[:] = values
                if name in UNITS:
                    variable.units = UNITS[name]
        report = validate_observations(temporary)
        with nc.Dataset(temporary) as dataset:
            for name, values in vectors.items():
                if not np.array_equal(dataset[name][:], values):
                    raise ValueError(f"Serialization changed {name}")
        if any(sha256(path) != digest for path, digest in digests.items()):
            raise ValueError("Source changed during preparation")
        # Hard-link publication is atomic and cannot clobber an existing file.
        os.link(temporary, output)
        report.update(selection_counts=counts, all_eligible_pixels_used=True,
                      spatial_thinning=False, source_sha256=digests[str(source)],
                      supplied_sigma_preserved=True,
                      sigma_source_sha256=digests[str(sigma_source)], output_sha256=sha256(output))
        return report
    finally:
        temporary.unlink(missing_ok=True)
