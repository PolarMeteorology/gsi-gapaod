# Observation and restart contracts

These are explicit, narrow interfaces for this research prototype, not a
universal observation format or a claim of compatibility with arbitrary WRF,
GSI or chemistry builds. No script derives or tunes uncertainty from validation
stations. The original daily-composite approximation and dense diagonal-R
limitations remain visible.

## Product names

| Stable reader key | Display name | Production time contract |
|---|---|---|
| `cams` | CAMS | `instantaneous_utc` |
| `maiac` | MAIAC | `daily_composite_representative_12utc` |
| `cf_rf_oi` | Gap-Filled AOD | `daily_composite_representative_12utc` |

The technical `cf_rf_oi` key is retained to preserve tested source identity. It
does not turn Gap-Filled AOD into a direct MODIS observation. In this application,
"native" means every eligible pixel of the **prepared product grid**; it does
not imply original 1 km MODIS Level-2 resolution.

## Vector NetCDF

One nonempty `observation` dimension; no more than 1,000,000 records per file
(the pinned Fortran reader's limit). Required one-dimensional vectors:

| Variable | Units | Validation |
|---|---|---|
| `latitude` | `degrees_north` | finite, −90 to 90 |
| `longitude` | `degrees_east` | finite, −180 to 180 |
| `aod` | `1` | finite, nonnegative; **zero is valid** |
| `error_stddev` | `1` | finite, strictly positive; standard deviation, not variance |
| `seconds_utc` | `seconds since 00:00:00 UTC on date_yyyymmdd` | 0 ≤ value < 86400 |
| `date_yyyymmdd` | integer | actual calendar date, 1900–2100 |
| `qc` | integer | zero for accepted, prepared observations |

No masked, fill or NaN values are allowed in these output vectors. Dates must
be real calendar dates. Daily-composite production observations have
`seconds_utc=43200`; that is a **representative 12 UTC assignment, not an
observed overpass time**. Synthetic fixtures use instantaneous times.

Two distinct metadata contracts are supported:

| Attribute | Synthetic fixture | Exploratory real-data pilot |
|---|---|---|
| `schema_version` | 2 | 3 |
| `synthetic_test` | 1 | 0 |
| `exploratory_real_data_pilot` | absent or 0 (writer emits 0) | 1 |
| `wavelength_nm` | 550 | 550 |
| `error_model` | `synthetic_known_sigma` | supplied-sigma policy name |
| `spatial_handling` | `independent_synthetic_points` | `full_native_land_sea_no_thinning` |

Both require `source_product` and `time_representation`. The package writer
also records source and uncertainty-source SHA-256 hashes, selection counts,
display name, source field, and scientific limitation notes.

Physical observation vectors must have primitive float32/float64 storage;
dates/QC must have signed integer storage. `scale_factor`, `add_offset` and `_Unsigned` packing/reinterpretation
attributes are rejected on required vectors: the Fortran reader consumes raw
NetCDF values. Python preparation may decode a packed **source product**, but
always materializes unpacked values in its output observation vectors.

The pinned real-data Fortran reader deliberately accepts only the archived
`non2012_calibrated_candidate_diagonal_R` uncertainty policy. Python can validate
other explicit policy names, but reports these as **not compatible with the
archived real reader**. Do not falsely relabel arbitrary errors as that archived
calibration. Supporting another error model requires an explicit reviewed reader
policy change and new tests. Metadata compatibility is not proof of GSI execution.

Optional preserved vectors include `native_flat_index`, `source_qc`,
`maiac_available`, `nearest_wrf_land` and
`outside_marginal_calibration_range`. The last three are explicit 0/1 flags
supplied by the caller; none is inferred from AOD magnitude. `maiac_available`
is a source-product availability flag, not a fraction of independent information
or a causal estimate of the contribution of filling.

## Preparing a product grid

Call `prepare_observations(config, output)` with a mapping or JSON config path.
Paths in a JSON file are relative to that file. The output is created only after
validation and is never overwritten.

```json
{
  "source_file": "my_daily_product.nc",
  "latitude_field": "lat",
  "longitude_field": "lon",
  "aod_field": "gap_filled_aod",
  "sigma_field": "supplied_error_stddev",
  "product": "cf_rf_oi",
  "date_yyyymmdd": 20120418,
  "time_representation": "daily_composite_representative_12utc",
  "seconds_utc": 43200,
  "error_model": "my_explicit_sigma_policy_REQUIRES_READER_REVIEW",
  "synthetic_test": false,
  "metadata_fields": {"maiac_available": "maiac_available"}
}
```

This is a **configuration template**, not evidence that the files, uncertainties
or reader policy exist. The full synthetic example is executable without real
data or upstream model executables.

Input requirements and optional controls:

- Latitude/longitude are either distinct 1-D axes or matching 2-D grids, with
  explicit coordinate units. AOD and sigma have units `1` and matching named
  dimensions/order. There is no silent transpose, broadcast or unit conversion.
- Select extra dimensions explicitly, e.g.
  `"field_indexers": {"gap_filled_aod": {"time": 0}, "supplied_error_stddev": {"product": 2}}`.
  No automatic first-time selection is made. The caller must verify that the
  chosen slice actually corresponds to the declared date/time.
- `sigma_file` may name a separate uncertainty file, but it must expose identical
  coordinates. **Sigma is mandatory:** eligible AOD with invalid sigma aborts
  preparation; it is not dropped, replaced or divided by the square root of N.
- Optional `qc_field` requires explicit nonempty `qc_accepted_values`. Source QC
  is preserved separately, while the prepared accepted vector has `qc=0`.
- Optional `bbox: [west, south, east, north]` selects existing pixels; it does not
  resample them. Antimeridian-crossing bounds are not implemented.
- Optional `seconds_field` uses a grid of explicit UTC seconds instead of scalar
  `seconds_utc`. Both cannot be specified simultaneously.
- Optional `metadata_fields` maps output names to input fields. Binary provenance
  flags are checked. Metadata cannot overwrite required observation vectors.
- Unknown settings (including unimplemented thinning controls) are errors.

Invalid or negative AOD is omitted and counted. QC and bounding-box exclusions
are counted separately. All remaining valid pixels, including sea pixels, are
written unchanged. A bounding box **does not establish membership in the GSI
interpolation interior**. The application must reconcile observation counts with
the reader's model-grid/time/QC acceptance diagnostics. This portable prototype
does not silently claim that all prepared pixels were assimilated.

More densely sampled input does not establish more independent information:
spatially correlated reconstruction and retrieval errors are not modeled by
diagonal R. The ×50 setting used in the case study scales **dust background-error
standard deviations**, not these AOD values, observation sigma or emissions.

## Aerosol-only restart transfer

`transfer_aerosols(background_restart, gsi_analysis, output, report_path=None)`
copies the pristine original forecast restart and updates only:

```text
sulf BC1 BC2 OC1 OC2 DUST_1 DUST_2 DUST_3 DUST_4 DUST_5
SEAS_1 SEAS_2 SEAS_3 SEAS_4 P25
```

Both files must have identical `Times`, `XLAT`, `XLONG` and matching aerosol
dimensions, order, storage dtype and units. Aerosols must be unpacked floating
point, finite, unmasked and nonnegative. Missing species, fill values, mismatched
grids, incompatible units or packed arrays abort. No implicit species mapping,
remapping, clipping or unit conversion is performed.

Every other restart variable and all original variable/global attributes are
verified exactly, using raw values. Meteorological writeback changes in GSI's
analysis file are **not copied** into the restart. Every transferred aerosol is
checked against the analysis, and input-file hashes are rechecked. An existing
output or report is never overwritten. A temporary output is validated before
atomic no-clobber publication. A zero-increment analysis is allowed and reported
as having no changed variables.

Data files and JSON reports are each published atomically without overwrite,
but the two destinations are **not one filesystem transaction**. If report
publication fails after data publication, the valid new data file is retained;
no original data are deleted or rolled back. This applies to the CLI as well.
A failed command may therefore leave its verified new observation/restart file
without a report. Inspect that file before choosing a new destination; retrying
the same destination will intentionally refuse to overwrite it. No partial JSON
report is published, and a concurrent writer's report is not replaced.

Passing this contract does **not** prove that WRF subsequently loaded the
analyzed values, stayed physically stable, or forecast skill improved. A real
integration must independently compare its first `wrfout` aerosol fields with
the transferred restart, monitor physical diagnostics, and validate forecasts
against withheld observations. Synthetic restart fixtures in this repository
are deliberately incomplete and **not runnable WRF restart files**.

## Diagnostic aggregation boundary

`analyze_cycle` evaluates one source/cycle at a time. `aggregate_reports`
currently requires exactly the same set of prepared source coordinates across
cycles, as well as matching source, uncertainty, time, domain and diagnostic
policies. A changing MAIAC availability footprint can therefore be analyzed
cycle by cycle but cannot be pooled through this strict helper. This restriction
is intentional; the helper does not silently intersect, reweight or merge
different grids. Nested model domains must be reported separately.
