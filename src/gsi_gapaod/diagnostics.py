"""Source-aware, diagonal-R AOD departure diagnostics (not causal influence).

The nominal precision sum and its shares are not independent information
content. Correlated errors, representativeness and product dependence are not
resolved by these summaries. No posterior error or station truth is inferred.
"""
from __future__ import annotations

from datetime import datetime
import hashlib
from pathlib import Path

import netCDF4
import numpy as np
from scipy.spatial import cKDTree

from .gsi_binary import DiagnosticError, DiagnosticBatch, read_iteration
from .observations import validate_observations, sha256


def _vector(dataset, name, n=None):
    if name not in dataset.variables:
        raise DiagnosticError(f"Required source variable missing: {name}")
    value = dataset[name][:]
    if np.ma.isMaskedArray(value) and np.any(np.ma.getmaskarray(value)):
        raise DiagnosticError(f"Masked source values are not allowed: {name}")
    value = np.asarray(value)
    if value.ndim != 1 or (n is not None and len(value) != n) or not np.isfinite(value).all():
        raise DiagnosticError(f"Invalid source vector shape/values: {name}")
    return value


def _source(path):
    try:
        validate_observations(path)
    except (ValueError, KeyError, TypeError) as error:
        raise DiagnosticError(f"Invalid source observation contract: {error}") from error
    with netCDF4.Dataset(path) as dataset:
        latitude = _vector(dataset, "latitude")
        n = len(latitude)
        if n == 0:
            raise DiagnosticError("Source contains no observations")
        vectors = {"latitude": latitude}
        for name in ("longitude", "aod", "error_stddev", "date_yyyymmdd", "seconds_utc",
                     "qc", "maiac_available", "nearest_wrf_land"):
            vectors[name] = _vector(dataset, name, n)
        if "native_flat_index" in dataset.variables:
            identifiers = _vector(dataset, "native_flat_index", n)
            if np.any(identifiers != np.rint(identifiers)) or len(np.unique(identifiers)) != n:
                raise DiagnosticError("Source native_flat_index values must be unique integers")
            vectors["native_flat_index"] = identifiers
        metadata = {name: getattr(dataset, name, None) for name in
                    ("source_product", "source_field", "wavelength_nm", "time_representation",
                     "error_model", "spatial_handling", "source_sha256")}
    if metadata["wavelength_nm"] is not None and abs(float(metadata["wavelength_nm"]) - 550.0) > 5e-5:
        raise DiagnosticError("Source wavelength is not 550 nm")
    if np.any(np.abs(latitude) > 90) or np.any(np.abs(vectors["longitude"]) > 360):
        raise DiagnosticError("Invalid source geographic coordinates")
    if np.any(vectors["aod"] < 0) or np.any(vectors["error_stddev"] <= 0):
        raise DiagnosticError("Source AOD must be nonnegative and sigma strictly positive")
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        nominal_precision = 1.0 / vectors["error_stddev"] ** 2
        precision_total = nominal_precision.sum()
    if not np.isfinite(nominal_precision).all() or not np.isfinite(precision_total) or np.any(nominal_precision <= 0):
        raise DiagnosticError("Source uncertainty cannot be represented as finite positive precision")
    for name in ("maiac_available", "nearest_wrf_land"):
        if not np.isin(vectors[name], (0, 1)).all():
            raise DiagnosticError(f"Source {name} must contain only 0/1 flags")
    if np.any(vectors["seconds_utc"] < 0) or np.any(vectors["seconds_utc"] >= 86400):
        raise DiagnosticError("Source seconds_utc must fall within the declared UTC day")
    if np.any(vectors["qc"] != np.rint(vectors["qc"])):
        raise DiagnosticError("Source QC flags must be integers")
    return vectors, metadata


def _grid_hash(source):
    coords = _coordinates(source["latitude"], source["longitude"])
    order = np.lexsort((coords[:, 1], coords[:, 0]))
    return hashlib.sha256(np.asarray(coords[order], dtype="<f8").tobytes()).hexdigest()


def _coordinates(latitude, longitude):
    # AOD source is a geographic grid, not a trajectory. Wrapping to [-180,180)
    # supports the archived European/African domains and the antimeridian tree.
    return np.column_stack((latitude, (longitude + 180.0) % 360.0 - 180.0))


def _join(source, batch: DiagnosticBatch, tolerance: float):
    coords = _coordinates(source["latitude"], source["longitude"])
    n = len(coords)
    # Periodic longitude replicas are needed only close to the antimeridian.
    margin = tolerance * 2
    west, east = np.flatnonzero(coords[:, 1] < -180 + margin), np.flatnonzero(coords[:, 1] > 180 - margin)
    all_coords = np.concatenate((coords, coords[west] + (0, 360), coords[east] - (0, 360)))
    identities = np.concatenate((np.arange(n), west, east))
    tree = cKDTree(all_coords)
    if n > 1:
        distance, _ = tree.query(coords, k=2, p=np.inf, workers=1)
        if np.any(distance[:, 1] <= tolerance * 2):
            raise DiagnosticError("Source coordinates are duplicate or ambiguous at matching tolerance")
    rows = batch.rows
    distance, index = tree.query(_coordinates(rows[:, 0], rows[:, 1]), k=1, p=np.inf, workers=1)
    if np.any(distance > tolerance):
        raise DiagnosticError(f"{int(np.sum(distance > tolerance))} diagnostic coordinates do not match source within {tolerance:g} deg")
    matched = identities[index]
    order = np.argsort(matched, kind="stable")
    sorted_ids, sorted_rows = matched[order], rows[order]
    unique_ids, first_indices, counts = np.unique(sorted_ids, return_index=True, return_counts=True)
    if not np.array_equal(unique_ids, np.arange(n)):
        raise DiagnosticError(f"Missing source observations: expected {n}, matched {len(unique_ids)}")
    first = sorted_rows[first_indices]
    duplicates = counts > 1
    # Compare the full selected-channel row bitwise-as-floats. Do not combine
    # different values merely because rounded geographic keys collide.
    if duplicates.any():
        reference = first[sorted_ids]
        if not np.array_equal(reference, sorted_rows):
            mismatch = np.any(reference != sorted_rows, axis=1)
            raise DiagnosticError(f"Unequal MPI halo duplicate diagnostics at source indices {sorted_ids[mismatch][:8].tolist()}")
    if not np.allclose(first[:, 3], source["aod"], rtol=1e-6, atol=3e-7):
        raise DiagnosticError("Diagnostic AOD does not round-trip source values")
    accepted = (first[:, 6] == 0) & (first[:, 5] > 0)
    if not np.allclose(first[accepted, 5], 1.0 / source["error_stddev"][accepted], rtol=1e-6, atol=0):
        raise DiagnosticError("Accepted diagnostic inverse sigma does not match source uncertainty")
    analysis = datetime.strptime(str(batch.header.analysis_time), "%Y%m%d%H")
    expected_hours = np.empty(n)
    dates = source["date_yyyymmdd"]
    if np.any(dates != np.rint(dates)):
        raise DiagnosticError("Source dates must be integer YYYYMMDD values")
    for date in np.unique(dates):
        midnight = datetime.strptime(str(int(date)), "%Y%m%d")
        selected = dates == date
        expected_hours[selected] = (midnight - analysis).total_seconds() / 3600 + source["seconds_utc"][selected] / 3600
    if not np.allclose(first[:, 2], expected_hours, rtol=0, atol=1e-6):
        raise DiagnosticError("Diagnostic relative observation time does not match source time")
    if np.any((source["qc"] != 0) & accepted):
        raise DiagnosticError("Source-QC rejected observation was accepted by GSI")
    return first, {"raw_records": len(rows), "unique_records": n,
                   "identical_halo_duplicates": int(np.sum(counts - 1)),
                   "observations_with_halo_duplicates": int(duplicates.sum()),
                   "max_coordinate_error_deg": float(np.max(distance)),
                   "coordinate_matching": "unambiguous nearest source coordinate; periodic longitude; L-infinity tolerance",
                   "coordinate_tolerance_deg": tolerance}


def _fit(rows, mask):
    accepted = mask & (rows[:, 6] == 0) & (rows[:, 5] > 0)
    departures = rows[accepted, 4]
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        normalized = departures * rows[accepted, 5]
        sum_precision = float(np.sum(rows[accepted, 5] ** 2))
        misfit = float(0.5 * np.sum(normalized ** 2))
        sse = float(np.sum(departures ** 2))
        departure_sum = float(np.sum(departures))
    if not np.isfinite((sum_precision, misfit, sse, departure_sum)).all():
        raise DiagnosticError("Departure/precision magnitude overflows diagnostic arithmetic")
    return {"accepted": int(accepted.sum()), "rejected": int(mask.sum() - accepted.sum()),
            "qc_nonzero": int(np.sum(mask & (rows[:, 6] != 0))),
            "zero_inverse_sigma": int(np.sum(mask & (rows[:, 5] == 0))),
            "sum_applied_diagonal_precision": sum_precision,
            "half_sum_squared_normalized_departure": misfit,
            "rmse": float(np.sqrt(sse / len(departures))) if len(departures) else None,
            "mean_observation_minus_model": departure_sum / len(departures) if len(departures) else None,
            "normalized_departure_rmse": float(np.sqrt(2 * misfit / len(departures))) if len(departures) else None}


def _groups(source, threshold):
    n = len(source["aod"])
    masks = {"all": np.ones(n, dtype=bool),
             "maiac_available": source["maiac_available"] == 1,
             "maiac_missing": source["maiac_available"] == 0,
             "land": source["nearest_wrf_land"] == 1,
             "sea": source["nearest_wrf_land"] == 0,
             "high_aod": source["aod"] >= threshold,
             "low_aod": source["aod"] < threshold}
    for origin in ("maiac_available", "maiac_missing"):
        for surface in ("land", "sea"):
            for load in ("high_aod", "low_aod"):
                masks[f"{origin}/{surface}/{load}"] = masks[origin] & masks[surface] & masks[load]
    return masks


def analyze_cycle(obs_path: str | Path, diagnostics_dir: str | Path, *,
                  coordinate_tolerance_deg: float = 3e-5,
                  high_aod_threshold: float = 0.5,
                  include_observations: bool = False) -> dict:
    """Join source observations to background/analysis GSI diagnostics.

    Missing, ambiguous, and unequal duplicate records raise DiagnosticError.
    Valid identical MPI halo records are counted and deduplicated only after
    matching to unique source coordinates. ``include_observations`` returns
    source-order arrays suitable for an external table without retaining a
    large list of per-row Python dictionaries.
    """
    if not (0 < coordinate_tolerance_deg <= 3e-5):
        raise ValueError("Coordinate tolerance must be positive and no greater than 3e-5 deg")
    if not np.isfinite(high_aod_threshold) or high_aod_threshold < 0:
        raise ValueError("High-AOD threshold must be finite and nonnegative")
    source, metadata = _source(obs_path)
    batches = [read_iteration(diagnostics_dir, iteration) for iteration in ("01", "03")]
    if batches[0].header.analysis_time != batches[1].header.analysis_time:
        raise DiagnosticError("Background and analysis diagnostic timestamps differ")
    for field in ("sensor", "platform", "kind", "wavelength_nm", "levels"):
        if getattr(batches[0].header, field) != getattr(batches[1].header, field):
            raise DiagnosticError(f"Background/analysis header mismatch: {field}")
    (background, join_b), (analysis, join_a) = [_join(source, batch, coordinate_tolerance_deg) for batch in batches]
    common = ((background[:, 6] == 0) & (background[:, 5] > 0) &
              (analysis[:, 6] == 0) & (analysis[:, 5] > 0))
    precision = 1.0 / source["error_stddev"] ** 2
    nominal_total = float(precision.sum())
    groups = {}
    for name, mask in _groups(source, high_aod_threshold).items():
        before, after = _fit(background, mask), _fit(analysis, mask)
        common_before, common_after = _fit(background, mask & common), _fit(analysis, mask & common)
        first_misfit = common_before["half_sum_squared_normalized_departure"]
        last_misfit = common_after["half_sum_squared_normalized_departure"]
        groups[name] = {"n": int(mask.sum()), "count_share": float(mask.mean()),
                        "sum_nominal_precision": float(precision[mask].sum()),
                        "nominal_precision_share": float(precision[mask].sum() / nominal_total),
                        "background": before, "analysis": after,
                        "common_accepted": int((mask & common).sum()),
                        "common_background": common_before, "common_analysis": common_after,
                        "common_misfit_reduction_fraction": (first_misfit - last_misfit) / first_misfit if first_misfit > 0 else None}
    report = {"schema_version": "gsi-gapaod-cycle-diagnostics-1.0", "analysis_time": batches[0].header.analysis_time,
              "observation_file": str(Path(obs_path).resolve()), "diagnostics_directory": str(Path(diagnostics_dir).resolve()),
              "observation_sha256": sha256(obs_path),
              "source": metadata, "n_source_observations": len(source["aod"]),
              "coordinate_grid_sha256": _grid_hash(source),
              "high_aod_threshold": high_aod_threshold,
              "interpretation": "In-sample observation-minus-model departures and diagonal-R misfit partition; NOT causal observation influence, FSOI, independent information, posterior uncertainty, or independent skill verification.",
              "source_origin_note": "maiac_available describes raw MAIAC availability at the product pixel, not necessarily an unchanged/raw MAIAC value or causal contribution.",
              "surface_note": "Land/sea uses nearest_wrf_land, not a fine-resolution observed coastline.",
              "background_diagnostics": {**batches[0].metadata(), "join": join_b},
              "analysis_diagnostics": {**batches[1].metadata(), "join": join_a},
              "groups": groups}
    if include_observations:
        report["observations"] = {name: values.tolist() for name, values in source.items()}
        report["observations"].update(
            background_departure=background[:, 4].tolist(), analysis_departure=analysis[:, 4].tolist(),
            background_normalized_departure=(background[:, 4] / source["error_stddev"]).tolist(),
            analysis_normalized_departure=(analysis[:, 4] / source["error_stddev"]).tolist(),
            background_qc=background[:, 6].astype(int).tolist(), analysis_qc=analysis[:, 6].astype(int).tolist(),
            background_inverse_sigma=background[:, 5].tolist(), analysis_inverse_sigma=analysis[:, 5].tolist())
    return report


def aggregate_reports(reports: list[dict]) -> dict:
    """Pool additive diagnostics, preserving count-weighted RMSE and mean.

    Call separately for distinct model domains when presenting a case study;
    nested domains overlap. Time-repeated observations are observation-cycle
    records, not unique independent samples. This is not a significance test.
    """
    if not reports:
        raise ValueError("At least one cycle report is required")
    if any(r.get("schema_version") != "gsi-gapaod-cycle-diagnostics-1.0" for r in reports):
        raise ValueError("Unsupported cycle report schema")
    threshold = reports[0]["high_aod_threshold"]
    names = set(reports[0]["groups"])
    if any(r["high_aod_threshold"] != threshold or set(r["groups"]) != names for r in reports):
        raise ValueError("Reports use different group definitions or thresholds")
    first = reports[0]
    source_fields = ("source_product", "wavelength_nm", "error_model", "time_representation", "spatial_handling")
    if any(r["source"].get(field) != first["source"].get(field)
           for r in reports for field in source_fields):
        raise ValueError("Cannot pool mixed source products, uncertainty/time/spatial policies, or wavelengths")
    if not first.get("coordinate_grid_sha256") or any(r.get("coordinate_grid_sha256") != first["coordinate_grid_sha256"] for r in reports):
        raise ValueError("Cannot pool different source coordinate grids; aggregate model domains separately")
    if any(r.get("domain") != first.get("domain") for r in reports):
        raise ValueError("Cannot pool different explicit model-domain labels")
    header_fields = ("sensor", "platform", "kind", "channels", "metadata_reals", "values_per_channel", "levels", "offset", "wavelength_nm")
    if any(r["background_diagnostics"]["header"].get(field) != first["background_diagnostics"]["header"].get(field)
           for r in reports for field in header_fields):
        raise ValueError("Cannot pool incompatible model/diagnostic header configurations")
    identities = [(r["observation_file"], r["diagnostics_directory"]) for r in reports]
    if len(set(identities)) != len(identities):
        raise ValueError("Repeated cycle report would double-count the same observation/diagnostic files")
    groups = {}
    n_total = sum(r["groups"]["all"]["n"] for r in reports)
    precision_total = sum(r["groups"]["all"]["sum_nominal_precision"] for r in reports)
    for name in reports[0]["groups"]:
        parts = [r["groups"][name] for r in reports]
        n = sum(p["n"] for p in parts)
        precision = sum(p["sum_nominal_precision"] for p in parts)
        group = {"n": n, "count_share": n / n_total,
                 "sum_nominal_precision": precision, "nominal_precision_share": precision / precision_total,
                 "common_accepted": sum(p["common_accepted"] for p in parts)}
        for stage in ("background", "analysis", "common_background", "common_analysis"):
            fits = [p[stage] for p in parts]
            sums = {key: sum(f[key] for f in fits) for key in
                    ("accepted", "rejected", "qc_nonzero", "zero_inverse_sigma",
                     "sum_applied_diagonal_precision", "half_sum_squared_normalized_departure")}
            accepted = sums["accepted"]
            sums["rmse"] = float(np.sqrt(sum(f["rmse"] ** 2 * f["accepted"] for f in fits if f["accepted"]) / accepted)) if accepted else None
            sums["mean_observation_minus_model"] = sum(f["mean_observation_minus_model"] * f["accepted"] for f in fits if f["accepted"]) / accepted if accepted else None
            sums["normalized_departure_rmse"] = float(np.sqrt(2 * sums["half_sum_squared_normalized_departure"] / accepted)) if accepted else None
            group[stage] = sums
        before = group["common_background"]["half_sum_squared_normalized_departure"]
        after = group["common_analysis"]["half_sum_squared_normalized_departure"]
        group["common_misfit_reduction_fraction"] = (before - after) / before if before > 0 else None
        groups[name] = group
    return {"schema_version": "gsi-gapaod-pooled-diagnostics-1.0", "cycle_count": len(reports),
            "analysis_times": [r["analysis_time"] for r in reports], "high_aod_threshold": threshold,
            "coordinate_grid_sha256": first["coordinate_grid_sha256"], "domain": first.get("domain"),
            "source_products": sorted({r["source"].get("source_product") or "unspecified" for r in reports}),
            "interpretation": "Pooled observation-cycle records, not independent unique observations. Nested domains overlap; pool domains separately for presentation. Diagonal-R misfit, NOT causal influence or independent skill.",
            "groups": groups}
