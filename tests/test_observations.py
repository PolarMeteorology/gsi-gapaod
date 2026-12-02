"""Small deterministic package-contract tests, not a GSI integration run."""
import tempfile
from pathlib import Path
import unittest

import netCDF4 as nc
import numpy as np

from gsi_gapaod.observations import prepare_observations, validate_observations, sha256


def grid(path):
    with nc.Dataset(path, "w") as dataset:
        dataset.createDimension("lat", 2)
        dataset.createDimension("lon", 3)
        for name, values, units in (("lat", [35, 36], "degrees_north"), ("lon", [25, 26, 27], "degrees_east")):
            v = dataset.createVariable(name, "f8", (name,))
            v[:] = values
            v.units = units
        for name, values in (("aod", [[0, .2, .8], [1.5, np.nan, -.1]]),
                             ("sigma", [[.1, .2, .3], [.4, np.nan, np.nan]]),
                             ("maiac_available", [[1, 0, 1], [0, 0, 0]]),
                             ("quality", [[0, 1, 0], [0, 0, 0]])):
            v = dataset.createVariable(name, "f8", ("lat", "lon"))
            v[:] = values
            v.units = "1"


class ObservationsTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.source = self.root / "grid.nc"
        grid(self.source)
        self.output = self.root / "observations.nc"
        self.config = dict(source_file=str(self.source), latitude_field="lat", longitude_field="lon",
                           aod_field="aod", sigma_field="sigma", product="cf_rf_oi", date_yyyymmdd=20120418,
                           time_representation="instantaneous_utc", seconds_utc=43200,
                           error_model="synthetic_known_sigma", synthetic_test=True,
                           metadata_fields={"maiac_available": "maiac_available"})

    def test_all_valid_native_values_sigma_and_zero_preserved(self):
        before = sha256(self.source)
        report = prepare_observations(self.config, self.output)
        self.assertEqual(before, sha256(self.source))
        self.assertEqual(report["observations"], 4)
        self.assertEqual(report["display_name"], "Gap-Filled AOD")
        self.assertFalse(report["legacy_real_reader_metadata_compatible"])
        self.assertFalse(report["gsi_execution_verified"])
        with nc.Dataset(self.output) as dataset:
            np.testing.assert_array_equal(dataset["aod"][:], [0, .2, .8, 1.5])
            np.testing.assert_array_equal(dataset["error_stddev"][:], [.1, .2, .3, .4])
            np.testing.assert_array_equal(dataset["maiac_available"][:], [1, 0, 1, 0])
            np.testing.assert_array_equal(dataset["native_flat_index"][:], [0, 1, 2, 3])
        self.assertEqual(report["selection_counts"]["invalid_aod_pixels"], 2)

    def test_invalid_sigma_is_hard_error_not_pixel_drop(self):
        for value in (0, -1, np.nan):
            with self.subTest(value=value):
                with nc.Dataset(self.source, "r+") as dataset:
                    dataset["sigma"][0, 0] = value
                with self.assertRaisesRegex(ValueError, "invalid supplied sigma"):
                    prepare_observations(self.config, self.output)
                self.assertFalse(self.output.exists())

    def test_qc_and_bbox_selection_counted_no_thinning(self):
        self.config.update(qc_field="quality", qc_accepted_values=[0], bbox=[24, 34, 26.5, 36.5])
        report = prepare_observations(self.config, self.output)
        self.assertEqual(report["observations"], 2)
        self.assertEqual(report["selection_counts"]["qc_rejected_valid_aod"], 1)
        self.assertEqual(report["selection_counts"]["outside_bbox_valid_qc"], 1)
        self.assertTrue(report["all_eligible_pixels_used"])

    def test_no_overwrite(self):
        prepare_observations(self.config, self.output)
        digest = sha256(self.output)
        with self.assertRaises(FileExistsError):
            prepare_observations(self.config, self.output)
        self.assertEqual(digest, sha256(self.output))

    def test_reject_unknown_options_and_non550(self):
        for extra in ({"stride": 3}, {"wavelength_nm": 500}):
            with self.subTest(extra=extra), self.assertRaises(ValueError):
                prepare_observations(dict(self.config, **extra), self.output)

    def test_time_identity_and_units_fail_closed(self):
        for updates in ({"seconds_utc": 86400}, {"seconds_utc": np.nan}, {"date_yyyymmdd": 20120230},
                        {"product": "MODIS"}, {"time_representation": "daily_composite_representative_12utc"},
                        {"time_representation": "unknown"}, {"error_model": ""}):
            with self.subTest(updates=updates), self.assertRaises(ValueError):
                prepare_observations(dict(self.config, **updates), self.output)
            self.assertFalse(self.output.exists())
        with nc.Dataset(self.source, "r+") as dataset:
            dataset["sigma"].units = "variance"
        with self.assertRaisesRegex(ValueError, "units"):
            prepare_observations(self.config, self.output)

    def test_product_identity_does_not_change_numeric_values(self):
        for product in ("cf_rf_oi", "maiac", "cams"):
            cfg = dict(self.config, product=product)
            if product == "cams":
                cfg["time_representation"] = "instantaneous_utc"
            output = self.root / f"{product}.nc"
            prepare_observations(cfg, output)
            with nc.Dataset(output) as dataset:
                np.testing.assert_array_equal(dataset["aod"][:], [0, .2, .8, 1.5])
                np.testing.assert_array_equal(dataset["error_stddev"][:], [.1, .2, .3, .4])

    def test_real_daily_schema_requires_representative_noon(self):
        cfg = dict(self.config, synthetic_test=False,
                   time_representation="daily_composite_representative_12utc",
                   error_model="non2012_calibrated_candidate_diagonal_R")
        with self.assertRaises(ValueError):
            prepare_observations(dict(cfg, seconds_utc=36000), self.output)
        report = prepare_observations(cfg, self.output)
        self.assertEqual(report["schema_version"], 3)
        self.assertTrue(report["legacy_real_reader_metadata_compatible"])
        self.assertFalse(report["synthetic_reader_metadata_compatible"])

    def test_weight_is_quarter_when_sigma_doubled(self):
        prepare_observations(self.config, self.output)
        with nc.Dataset(self.output) as dataset:
            sigma1 = dataset["error_stddev"][:]
        with nc.Dataset(self.source, "r+") as dataset:
            dataset["sigma"][:] = dataset["sigma"][:] * 2
        prepare_observations(self.config, self.root / "doubled.nc")
        with nc.Dataset(self.root / "doubled.nc") as dataset:
            sigma2 = dataset["error_stddev"][:]
        np.testing.assert_array_equal(1 / sigma2**2, .25 / sigma1**2)

    def test_separate_sigma_grid_must_match(self):
        other = self.root / "sigma.nc"
        grid(other)
        self.config["sigma_file"] = str(other)
        with nc.Dataset(other, "r+") as dataset:
            dataset["lon"][1] = 26.1
        with self.assertRaisesRegex(ValueError, "coordinates"):
            prepare_observations(self.config, self.output)

    def test_extra_dimensions_require_explicit_indexers(self):
        with nc.Dataset(self.source, "r+") as dataset:
            dataset.createDimension("Time", 1)
            var = dataset.createVariable("timed_aod", "f8", ("Time", "lat", "lon"))
            var[:] = dataset["aod"][:][None]
            var.units = "1"
        self.config["aod_field"] = "timed_aod"
        with self.assertRaises(ValueError):
            prepare_observations(self.config, self.output)
        self.config["field_indexers"] = {"timed_aod": {"Time": 0}}
        self.assertEqual(prepare_observations(self.config, self.output)["observations"], 4)

    def test_no_implicit_axis_transpose(self):
        with nc.Dataset(self.source, "r+") as dataset:
            var = dataset.createVariable("transposed", "f8", ("lon", "lat"))
            var[:] = dataset["aod"][:].T
            var.units = "1"
        self.config["aod_field"] = "transposed"
        with self.assertRaisesRegex(ValueError, "dimension"):
            prepare_observations(self.config, self.output)

    def test_corrupted_vector_is_rejected(self):
        prepare_observations(self.config, self.output)
        with nc.Dataset(self.output, "r+") as dataset:
            dataset["native_flat_index"][1] = 0
        with self.assertRaisesRegex(ValueError, "duplicated"):
            validate_observations(self.output)

    def test_schema2_matches_fortran_optional_pilot_flag(self):
        prepare_observations(self.config, self.output)
        with nc.Dataset(self.output, "r+") as dataset:
            dataset.delncattr("exploratory_real_data_pilot")
        self.assertTrue(validate_observations(self.output)["synthetic_reader_metadata_compatible"])
        with nc.Dataset(self.output, "r+") as dataset:
            dataset.exploratory_real_data_pilot = 1
        with self.assertRaisesRegex(ValueError, "pilot"):
            validate_observations(self.output)

    def test_packed_observation_vectors_rejected_before_fortran_raw_read(self):
        for variable, attribute, value in (("aod", "scale_factor", .1), ("error_stddev", "add_offset", .01),
                                           ("qc", "_Unsigned", "true")):
            with self.subTest(variable=variable, attribute=attribute):
                output = self.root / f"packed_{variable}.nc"
                prepare_observations(self.config, output)
                with nc.Dataset(output, "r+") as dataset:
                    dataset[variable].setncattr(attribute, value)
                with self.assertRaisesRegex(ValueError, "packed or reinterpreted"):
                    validate_observations(output)

    def test_float_stored_qc_rejected(self):
        prepare_observations(self.config, self.output)
        with nc.Dataset(self.output, "r+") as dataset:
            dataset.renameVariable("qc", "original_qc")
            dataset.createVariable("qc", "f8", ("observation",))[:] = .5
        with self.assertRaisesRegex(ValueError, "integer storage"):
            validate_observations(self.output)

    def test_integer_physical_vector_rejected(self):
        prepare_observations(self.config, self.output)
        with nc.Dataset(self.output, "r+") as dataset:
            dataset.renameVariable("aod", "original_aod")
            variable = dataset.createVariable("aod", "i4", ("observation",))
            variable[:] = 1
            variable.units = "1"
        with self.assertRaisesRegex(ValueError, "float32 or float64"):
            validate_observations(self.output)

    def test_unsigned_integer_qc_rejected(self):
        prepare_observations(self.config, self.output)
        with nc.Dataset(self.output, "r+") as dataset:
            dataset.renameVariable("qc", "original_qc")
            dataset.createVariable("qc", "u4", ("observation",))[:] = 0
        with self.assertRaisesRegex(ValueError, "signed integer storage"):
            validate_observations(self.output)

    def test_packed_source_is_explicitly_decoded_into_unpacked_output(self):
        with nc.Dataset(self.source, "r+") as dataset:
            source_values = dataset["aod"][:]
            dataset["aod"].scale_factor = .1
            dataset["aod"][:] = source_values
        prepare_observations(self.config, self.output)
        with nc.Dataset(self.output) as dataset:
            self.assertNotIn("scale_factor", dataset["aod"].ncattrs())
            np.testing.assert_allclose(dataset["aod"][:], [0, .2, .8, 1.5], rtol=1e-15)


if __name__ == "__main__":
    unittest.main()
