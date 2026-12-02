import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import netCDF4 as nc
import numpy as np

from gsi_gapaod.observations import sha256
from gsi_gapaod.restart import SPECIES, transfer_aerosols


def restart(path, factor=1.0, meteorology=280.0):
    with nc.Dataset(path, "w") as dataset:
        for dim, size in (("Time", 1), ("DateStrLen", 19), ("bottom_top", 2), ("south_north", 2), ("west_east", 3)):
            dataset.createDimension(dim, size)
        dataset.TITLE = "SYNTHETIC file-contract fixture, not a WRF restart simulation"
        times = dataset.createVariable("Times", "S1", ("Time", "DateStrLen"))
        times[:] = np.array(list("2012-04-18_12:00:00"), dtype="S1")[None]
        dims = ("Time", "bottom_top", "south_north", "west_east")
        for field in SPECIES:
            var = dataset.createVariable(field, "f4", dims)
            var.units = "synthetic_mixing_ratio_unit"
            var[:] = np.arange(12, dtype="f4").reshape(1, 2, 2, 3) * factor
        var = dataset.createVariable("T", "f4", dims)
        var.units = "K"
        var[:] = meteorology
        for name, value in (("XLAT", 35), ("XLONG", 25)):
            var = dataset.createVariable(name, "f4", ("Time", "south_north", "west_east"))
            var[:] = value + np.arange(6).reshape(1, 2, 3) * .1


class RestartTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.prior, self.analysis, self.output = [self.root / name for name in ("prior.nc", "analysis.nc", "result.nc")]
        restart(self.prior)
        restart(self.analysis, factor=2, meteorology=300)

    def test_aerosol_only_exact_sources_unchanged(self):
        before = [sha256(p) for p in (self.prior, self.analysis)]
        report_path = self.root / "report.json"
        report = transfer_aerosols(self.prior, self.analysis, self.output, report_path)
        self.assertEqual(before, [sha256(p) for p in (self.prior, self.analysis)])
        self.assertTrue(report["non_aerosol_restart_exact"])
        self.assertEqual(set(report["changed_variables"]), set(SPECIES))
        self.assertFalse(report["forecast_integration_tested"])
        self.assertEqual(json.loads(report_path.read_text()), report)
        with nc.Dataset(self.prior) as prior, nc.Dataset(self.analysis) as analysis, nc.Dataset(self.output) as result:
            np.testing.assert_array_equal(prior["T"][:], result["T"][:])
            self.assertFalse(np.array_equal(analysis["T"][:], result["T"][:]))
            for field in SPECIES:
                np.testing.assert_array_equal(analysis[field][:], result[field][:])

    def test_negative_nonfinite_and_fill_rejected(self):
        for value in (-1, np.nan, np.inf, nc.default_fillvals["f4"]):
            with self.subTest(value=value):
                with nc.Dataset(self.analysis, "r+") as dataset:
                    dataset["DUST_1"][0, 0, 0, 0] = value
                with self.assertRaises(ValueError):
                    transfer_aerosols(self.prior, self.analysis, self.output)
                self.assertFalse(self.output.exists())

    def test_time_mismatch_rejected(self):
        with nc.Dataset(self.analysis, "r+") as dataset:
            dataset["Times"][0, 9] = b"9"
        with self.assertRaisesRegex(ValueError, "Times"):
            transfer_aerosols(self.prior, self.analysis, self.output)

    def test_grid_mismatch_rejected(self):
        with nc.Dataset(self.analysis, "r+") as dataset:
            dataset["XLONG"][0, 0, 0] += 1
        with self.assertRaisesRegex(ValueError, "XLONG"):
            transfer_aerosols(self.prior, self.analysis, self.output)

    def test_unit_mismatch_rejected(self):
        with nc.Dataset(self.analysis, "r+") as dataset:
            dataset["sulf"].units = "unknown"
        with self.assertRaisesRegex(ValueError, "units"):
            transfer_aerosols(self.prior, self.analysis, self.output)

    def test_missing_species_rejected(self):
        with nc.Dataset(self.analysis, "r+") as dataset:
            dataset.renameVariable("sulf", "not_sulf")
        with self.assertRaisesRegex(ValueError, "Missing aerosol"):
            transfer_aerosols(self.prior, self.analysis, self.output)

    def test_existing_output_never_overwritten(self):
        transfer_aerosols(self.prior, self.analysis, self.output)
        digest = sha256(self.output)
        with self.assertRaises(FileExistsError):
            transfer_aerosols(self.prior, self.analysis, self.output)
        self.assertEqual(digest, sha256(self.output))

    def test_existing_report_prevents_transfer(self):
        report = self.root / "existing.json"
        with report.open("x") as handle:
            handle.write("{}")
        with self.assertRaises(FileExistsError):
            transfer_aerosols(self.prior, self.analysis, self.output, report)
        self.assertFalse(self.output.exists())

    def test_zero_increment_permitted(self):
        report = transfer_aerosols(self.prior, self.prior, self.output)
        self.assertEqual(report["changed_variables"], [])

    def test_report_publication_failure_leaves_valid_data_no_partial_report(self):
        report = self.root / "report.json"
        link = os.link
        def fail_report(source, destination):
            if Path(destination) == report:
                raise PermissionError("Simulated report publication failure")
            link(source, destination)
        with patch("gsi_gapaod.restart.os.link", side_effect=fail_report):
            with self.assertRaises(PermissionError):
                transfer_aerosols(self.prior, self.analysis, self.output, report)
        self.assertTrue(self.output.exists())
        self.assertFalse(report.exists())
        self.assertEqual(list(self.root.glob(".*.partial")), [])
        with nc.Dataset(self.prior) as prior, nc.Dataset(self.analysis) as analysis, nc.Dataset(self.output) as result:
            np.testing.assert_array_equal(result["T"][:], prior["T"][:])
            np.testing.assert_array_equal(result["DUST_1"][:], analysis["DUST_1"][:])

    def test_concurrent_report_never_overwritten(self):
        report = self.root / "report.json"
        link = os.link
        def concurrent_report(source, destination):
            if Path(destination) == report:
                with report.open("x") as handle:
                    handle.write("other writer's report")
            link(source, destination)
        with patch("gsi_gapaod.restart.os.link", side_effect=concurrent_report):
            with self.assertRaises(FileExistsError):
                transfer_aerosols(self.prior, self.analysis, self.output, report)
        self.assertTrue(self.output.exists())
        self.assertEqual(report.read_text(), "other writer's report")
        self.assertEqual(list(self.root.glob(".*.partial")), [])


if __name__ == "__main__":
    unittest.main()
