"""Test provenance partitions and fail-closed observation/diagnostic joins."""
import json
from copy import deepcopy

import netCDF4
import numpy as np
import pytest

from gsi_gapaod.diagnostics import analyze_cycle, aggregate_reports
from gsi_gapaod.gsi_binary import DiagnosticError
from gsi_gapaod.observations import UNITS
from test_gsi_binary import diagnostic_bytes


def source_file(path, *, latitude=None, longitude=None, sigma=None, flags=None, aod=None):
    latitude = [30.125, 30.175, 31.125, 31.175] if latitude is None else latitude
    longitude = [21.725, 21.775, 22.725, 22.775] if longitude is None else longitude
    sigma = [0.25, 0.25, 0.1, 0.1] if sigma is None else sigma
    aod = [0.8, 0.6, 0.2, 0.1] if aod is None else aod
    with netCDF4.Dataset(path, "w") as dataset:
        dataset.createDimension("observation", 4)
        values = {"latitude": latitude, "longitude": longitude, "aod": aod,
                  "error_stddev": sigma, "seconds_utc": [43200] * 4,
                  "date_yyyymmdd": [20120418] * 4, "qc": [0] * 4,
                  "maiac_available": [1, 0, 1, 0] if flags is None else flags,
                  "nearest_wrf_land": [1, 1, 0, 0], "native_flat_index": [1, 2, 3, 4]}
        for name, value in values.items():
            dtype = "i4" if name in ("date_yyyymmdd", "qc", "native_flat_index") else "f8"
            variable = dataset.createVariable(name, dtype, ("observation",))
            variable[:] = value
            if name in UNITS:
                variable.units = UNITS[name]
        dataset.wavelength_nm = 550.0
        dataset.source_product = "cf_rf_oi"
        dataset.schema_version = 2
        dataset.synthetic_test = 1
        dataset.exploratory_real_data_pilot = 0
        dataset.time_representation = "instantaneous_utc"
        dataset.error_model = "synthetic_known_sigma"
        dataset.spatial_handling = "independent_synthetic_points"
    return values


def cycle(tmp_path, *, duplicate=False, unequal=False, source_kwargs=None):
    path = tmp_path / "obs.nc"
    values = source_file(path, **(source_kwargs or {}))
    for iteration, departures in ((1, [0.4, 0.2, -0.1, -0.05]), (3, [0.2, 0.1, -0.05, -0.025])):
        rows = np.column_stack((values["latitude"], values["longitude"], [0] * 4,
                                values["aod"], departures, 1 / np.asarray(values["error_stddev"]), [0] * 4))
        (tmp_path / f"pe0000.grid_aod_test_{iteration:02d}").write_bytes(diagnostic_bytes(rows, iteration))
        if duplicate:
            halo = rows[:1].copy()
            if unequal:
                halo[0, 4] += 0.01
            (tmp_path / f"pe0001.grid_aod_test_{iteration:02d}").write_bytes(diagnostic_bytes(halo, iteration, with_header=False))
    return path


def test_expected_partition_metrics_and_normalized_departures(tmp_path):
    path = cycle(tmp_path)
    report = analyze_cycle(path, tmp_path, include_observations=True)
    json.dumps(report, allow_nan=False)
    assert len(report["observation_sha256"]) == 64
    groups = report["groups"]
    assert groups["all"]["n"] == 4
    assert groups["maiac_missing"]["n"] == 2
    assert groups["land"]["n"] == 2
    assert groups["high_aod"]["n"] == 2
    assert groups["all"]["sum_nominal_precision"] == pytest.approx(232)
    assert groups["maiac_missing"]["nominal_precision_share"] == pytest.approx(0.5)
    assert groups["all"]["background"]["half_sum_squared_normalized_departure"] == pytest.approx(2.225)
    assert groups["all"]["analysis"]["half_sum_squared_normalized_departure"] == pytest.approx(2.225 / 4)
    assert groups["all"]["common_misfit_reduction_fraction"] == pytest.approx(0.75)
    np.testing.assert_allclose(report["observations"]["background_normalized_departure"], [1.6, 0.8, -1, -0.5])
    crossed = [v for k, v in groups.items() if "/" in k]
    assert sum(g["n"] for g in crossed) == 4
    assert sum(g["sum_nominal_precision"] for g in crossed) == pytest.approx(232)


def test_identical_halo_duplicates_deduplicated_after_source_join(tmp_path):
    path = cycle(tmp_path, duplicate=True)
    report = analyze_cycle(path, tmp_path)
    assert report["background_diagnostics"]["join"]["identical_halo_duplicates"] == 1
    assert report["groups"]["all"]["n"] == 4


def test_unequal_halo_duplicates_rejected(tmp_path):
    path = cycle(tmp_path, duplicate=True, unequal=True)
    with pytest.raises(DiagnosticError, match="Unequal MPI"):
        analyze_cycle(path, tmp_path)


def test_rounding_key_collisions_do_not_merge_distinct_observations(tmp_path):
    # Two different coordinates would share a key if blindly rounded to 0.001.
    path = cycle(tmp_path, source_kwargs={"latitude": [30.1251, 30.1253, 31.125, 31.175],
                                         "longitude": [21.7251, 21.7253, 22.725, 22.775]})
    report = analyze_cycle(path, tmp_path)
    assert report["groups"]["all"]["n"] == 4
    assert report["background_diagnostics"]["join"]["identical_halo_duplicates"] == 0


def test_ambiguous_source_coordinates_rejected(tmp_path):
    path = cycle(tmp_path, source_kwargs={"latitude": [30.125, 30.12501, 31.125, 31.175],
                                         "longitude": [21.725, 21.72501, 22.725, 22.775]})
    with pytest.raises(DiagnosticError, match="ambiguous"):
        analyze_cycle(path, tmp_path)


@pytest.mark.parametrize("variable,value,match", [("aod", 2.0, "AOD"),
                                                    ("error_stddev", 0.8, "sigma"),
                                                    ("seconds_utc", 43300, "time"),
                                                    ("maiac_available", 2, "0/1"),
                                                    ("longitude", 10, "coordinates"),
                                                    ("qc", 1, "qc must be zero")])
def test_source_mismatches_fail_closed(tmp_path, variable, value, match):
    path = cycle(tmp_path)
    with netCDF4.Dataset(path, "r+") as dataset:
        dataset[variable][0] = value
    with pytest.raises(DiagnosticError, match=match):
        analyze_cycle(path, tmp_path)


def test_missing_diagnostic_observation_rejected(tmp_path):
    path = cycle(tmp_path)
    rank = tmp_path / "pe0000.grid_aod_test_01"
    rank.write_bytes(rank.read_bytes()[:-352])
    with pytest.raises(DiagnosticError, match="Missing source"):
        analyze_cycle(path, tmp_path)


def test_rejected_points_not_misrepresented_as_accepted_and_common_fit_used(tmp_path):
    path = cycle(tmp_path)
    rows = [[30.125, 21.725, 0, 0.8, 0.2, 0, 1], [30.175, 21.775, 0, 0.6, 0.1, 4, 0],
            [31.125, 22.725, 0, 0.2, -0.05, 10, 0], [31.175, 22.775, 0, 0.1, -0.025, 10, 0]]
    (tmp_path / "pe0000.grid_aod_test_03").write_bytes(diagnostic_bytes(rows, iteration=3))
    report = analyze_cycle(path, tmp_path)
    group = report["groups"]["all"]
    assert group["analysis"]["accepted"] == 3
    assert group["analysis"]["qc_nonzero"] == 1
    assert group["common_accepted"] == 3
    assert group["common_misfit_reduction_fraction"] == pytest.approx(0.75)


def test_antimeridian_matching(tmp_path):
    path = cycle(tmp_path, source_kwargs={"longitude": [-0.275, -0.225, 180.0, -179.95]})
    # Archived diagnostic longitudes can use 0..360 even when source uses -180..180.
    for iteration, departures in ((1, [0.4, 0.2, -0.1, -0.05]), (3, [0.2, 0.1, -0.05, -0.025])):
        rows = np.column_stack(([30.125, 30.175, 31.125, 31.175], [359.725, 359.775, 180, 180.05],
                                [0] * 4, [0.8, 0.6, 0.2, 0.1], departures, [4, 4, 10, 10], [0] * 4))
        (tmp_path / f"pe0000.grid_aod_test_{iteration:02d}").write_bytes(diagnostic_bytes(rows, iteration))
    report = analyze_cycle(path, tmp_path)
    assert report["groups"]["all"]["n"] == 4


def test_tolerance_cannot_be_loosened(tmp_path):
    with pytest.raises(ValueError, match="3e-5"):
        analyze_cycle("unused", "unused", coordinate_tolerance_deg=0.001)


def test_pooled_metrics_use_counts_and_additive_misfit(tmp_path):
    path = cycle(tmp_path)
    report = analyze_cycle(path, tmp_path)
    next_report = deepcopy(report)
    next_report["diagnostics_directory"] += "_next_cycle"
    next_report["observation_file"] += "_next_cycle"
    next_report["analysis_time"] = 2012041912
    pooled = aggregate_reports([report, next_report])
    group = pooled["groups"]["all"]
    assert pooled["cycle_count"] == 2
    assert group["n"] == 8
    assert group["sum_nominal_precision"] == pytest.approx(464)
    assert group["background"]["rmse"] == pytest.approx(report["groups"]["all"]["background"]["rmse"])
    assert group["background"]["half_sum_squared_normalized_departure"] == pytest.approx(4.45)
    assert group["common_misfit_reduction_fraction"] == pytest.approx(0.75)
    json.dumps(pooled, allow_nan=False)


def test_pooling_incompatible_thresholds_rejected(tmp_path):
    path = cycle(tmp_path)
    first = analyze_cycle(path, tmp_path)
    second = analyze_cycle(path, tmp_path, high_aod_threshold=1.0)
    with pytest.raises(ValueError, match="different"):
        aggregate_reports([first, second])


@pytest.mark.parametrize("mutation", ["source_product", "error_model", "grid", "domain", "levels", "repeat"])
def test_pooling_incompatible_sources_and_duplicate_cycles_rejected(tmp_path, mutation):
    path = cycle(tmp_path)
    report = analyze_cycle(path, tmp_path)
    other = deepcopy(report)
    if mutation in ("source_product", "error_model"):
        other["source"][mutation] = "different"
    elif mutation == "grid":
        other["coordinate_grid_sha256"] = "other"
    elif mutation == "domain":
        other["domain"] = "d02"
    elif mutation == "levels":
        other["background_diagnostics"]["header"]["levels"] = 99
    with pytest.raises(ValueError):
        aggregate_reports([report, other])


@pytest.mark.parametrize("mutation", ["units", "wavelength", "product", "invalid_date", "missing_wavelength"])
def test_source_metadata_contract_is_required(tmp_path, mutation):
    path = cycle(tmp_path)
    with netCDF4.Dataset(path, "r+") as dataset:
        if mutation == "units":
            dataset["aod"].units = "percent"
        elif mutation == "wavelength":
            dataset.wavelength_nm = 500.0
        elif mutation == "missing_wavelength":
            dataset.delncattr("wavelength_nm")
        elif mutation == "product":
            dataset.source_product = "unspecified"
        elif mutation == "invalid_date":
            dataset["date_yyyymmdd"][0] = 20120231
    with pytest.raises(DiagnosticError):
        analyze_cycle(path, tmp_path)


def test_finite_but_unrepresentable_precision_rejected(tmp_path):
    path = cycle(tmp_path)
    with netCDF4.Dataset(path, "r+") as dataset:
        dataset["error_stddev"][0] = 1e-300
    with pytest.raises(DiagnosticError, match="precision"):
        analyze_cycle(path, tmp_path)
