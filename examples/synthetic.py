#!/usr/bin/env python3
"""Exercise portable file contracts without WRF/GSI executables or real data.

The 'analysis' here is deliberately fabricated. Neither successful execution
nor the toy aerosol increment constitutes scientific/model validation.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import netCDF4 as nc
import numpy as np

from gsi_gapaod.observations import prepare_observations
from gsi_gapaod.restart import SPECIES, transfer_aerosols


def write_grid(path):
    with nc.Dataset(path, "w", clobber=False) as dataset:
        dataset.title = "Synthetic AOD preparation fixture; not observations"
        dataset.createDimension("latitude", 3)
        dataset.createDimension("longitude", 4)
        for name, values, units in (("latitude", [34, 35, 36], "degrees_north"),
                                    ("longitude", [25, 26, 27, 28], "degrees_east")):
            var = dataset.createVariable(name, "f8", (name,))
            var[:] = values
            var.units = units
        aod = np.array([[0, .2, .3, .4], [.2, .8, 1.2, .5], [.1, .4, .7, np.nan]])
        for name, values in (("aod", aod), ("sigma", np.full_like(aod, .15)),
                             ("maiac_available", [[1, 1, 0, 1], [0, 0, 1, 0], [1, 0, 0, 0]])):
            var = dataset.createVariable(name, "f8", ("latitude", "longitude"))
            var[:] = values
            var.units = "1"


def write_restart_fixture(path, *, fabricated_increment=False):
    with nc.Dataset(path, "w", clobber=False) as dataset:
        dataset.title = "Synthetic GOCART field-contract fixture; not a runnable WRF restart"
        for name, length in (("Time", 1), ("DateStrLen", 19), ("bottom_top", 2),
                             ("south_north", 2), ("west_east", 3)):
            dataset.createDimension(name, length)
        var = dataset.createVariable("Times", "S1", ("Time", "DateStrLen"))
        var[:] = np.asarray(list("2012-04-18_12:00:00"), dtype="S1")[None]
        dims = ("Time", "bottom_top", "south_north", "west_east")
        for name in SPECIES:
            var = dataset.createVariable(name, "f4", dims)
            var.units = "synthetic_mixing_ratio_unit"
            var[:] = np.arange(12).reshape(1, 2, 2, 3) * (.2 if fabricated_increment else .1)
        var = dataset.createVariable("T", "f4", dims)
        var.units = "K"
        var[:] = 300 if fabricated_increment else 280  # Must NOT transfer this.
        for name, start in (("XLAT", 35), ("XLONG", 25)):
            var = dataset.createVariable(name, "f4", ("Time", "south_north", "west_east"))
            var[:] = start + .1 * np.arange(6).reshape(1, 2, 3)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    output = args.output
    if output.is_symlink() or (output.exists() and (not output.is_dir() or any(output.iterdir()))):
        parser.error("--output must be a new or empty non-symlink directory")
    output.mkdir(parents=True, exist_ok=True)
    write_grid(output / "synthetic_grid.nc")
    config = dict(source_file="synthetic_grid.nc", latitude_field="latitude", longitude_field="longitude",
                  aod_field="aod", sigma_field="sigma", product="cf_rf_oi", date_yyyymmdd=20120418,
                  seconds_utc=43200, time_representation="instantaneous_utc",
                  error_model="synthetic_known_sigma", synthetic_test=True,
                  metadata_fields={"maiac_available": "maiac_available"})
    with (output / "synthetic_config.json").open("x") as handle:
        json.dump(config, handle, indent=2)
        handle.write("\n")
    preparation = prepare_observations(output / "synthetic_config.json", output / "synthetic_observations.nc")
    write_restart_fixture(output / "synthetic_background.nc")
    write_restart_fixture(output / "fabricated_analysis.nc", fabricated_increment=True)
    transfer = transfer_aerosols(output / "synthetic_background.nc", output / "fabricated_analysis.nc",
                                output / "synthetic_transferred.nc", output / "restart_contract_report.json")
    report = {"synthetic_only": True, "wrf_or_gsi_executed": False,
              "forecast_skill_demonstrated": False, "preparation": preparation, "restart_transfer": transfer,
              "warning": "Analysis aerosol values are fabricated solely to test exact file transfer; do not use as a scientific experiment."}
    with (output / "synthetic_report.json").open("x") as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write("\n")
    print(json.dumps({"output": str(output.resolve()), "synthetic_only": True,
                      "wrf_or_gsi_executed": False, "observations": preparation["observations"],
                      "aerosol_only_transfer_passed": transfer["passed"]}, indent=2))


if __name__ == "__main__":
    main()
