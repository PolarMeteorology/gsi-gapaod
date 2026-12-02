# GSI/CRTM integration: tested scope, not a new minimizer

The optional Fortran overlay targets **DTC comGSIv3.7_EnKFv1.3**, WRF-ARW
mass-core GOCART aerosol analysis, regional 3D-Var and monochromatic 550 nm AOD.
It preserves the existing variational minimizer. It does not implement a new
3D-Var algorithm, infer aerosol composition from AOD, or estimate correlated
observation errors.

## What is distributed

Five small exact-baseline patches in `integration/patches/` modify upstream
files; the original GSI source is **not** redistributed. The staged files retain
their original author/history prologs. Two new modules in `integration/fortran/`
provide an explicit NetCDF observation reader and a scoped 550 nm adapter.
`integration/manifest.json` pins input, patch and output SHA-256 hashes.

| File | Change and reason |
| --- | --- |
| `read_obs.F90` | Route `grid_aod` without treating its NetCDF file as BUFR. |
| `read_aerosol.f90` | Dispatch to the dedicated product reader. |
| `read_grid_aod.f90` | Check identity, UTC time, units, dimensions, wavelength, uncertainty and QC; reject missing/nonfinite values; retain valid zero AOD. |
| `setupaod.f90` | Carry external per-pixel sigma without replacing it with the MODIS formula; initialize aerosol-only mode; bracket the 550 nm adapter. |
| `radiance_mod.f90` | Preserve GOCART initialization without active radiances and include the P25 analysis Jacobian. |
| `crtm_interface.f90` | Route AOD-only optics; initialize saturation humidity and optical-depth adjoint seeds; correct the P25 chain-rule factor. |
| `grid_aod_spectral.f90` | Evaluate aerosol optical tables at 550 nm within the AOD branch, then restore the original spectral metadata. |

Compatibility repairs and derivative corrections are documented engineering
contributions, **not claims that the original GSI/CRTM physics is our invention**.
Several repairs follow behavior in the NCAR GSI source; attribution remains in
the comments. The P25 forward mapper is unchanged: P25 is partitioned into dust1
and dust2 with weights 0.78 and 0.22, so its derivative must follow the same map.
It is not introduced as an additional physical CRTM aerosol species.

## Exact supported observation modes

One product is allowed per observation file and analysis. Technical IDs are
`cams` (local ID 201), `maiac` (202), and `cf_rf_oi` (203). These are **local
identifiers, not WMO IDs**. The user-facing name for `cf_rf_oi` is **Gap-Filled
AOD**; the historical key is retained for archive compatibility.

The `v.modis_terra` sensor string is used only as an explicitly checked CRTM
20-channel computational carrier. It does **not** assert satellite observation
origin. Channel 4 is scoped to 550 nm for `grid_aod`; ordinary MODIS branches
retain their native band. No coefficient files are edited.

The reader accepts only these two deliberately distinct schemas:

| Attribute | Synthetic schema 2 | Real pilot schema 3 |
| --- | --- | --- |
| `synthetic_test` | `1` | `0` |
| `exploratory_real_data_pilot` | not required | `1` |
| `error_model` | `synthetic_known_sigma` | `non2012_calibrated_candidate_diagonal_R` |
| `spatial_handling` | `independent_synthetic_points` | `full_native_land_sea_no_thinning` |
| `time_representation` | `instantaneous_utc` | CAMS: `instantaneous_utc`; MAIAC/Gap-Filled: `daily_composite_representative_12utc` |
| `wavelength_nm` | `550` | `550` |

The real schema preserves the event study's explicit provisional uncertainty
policy. It is not a claim that this calibration is suitable for another region,
year, sensor, land/ocean class or reconstruction. Arbitrary observation-error
policies are **not** enabled by relabeling metadata: a new policy requires a
reviewed reader/schema extension and independent validation. A daily composite
at representative 12 UTC is not an instantaneous satellite measurement.

Vectors on the `observation` dimension are `latitude` (`degrees_north`),
`longitude` (`degrees_east`), `aod` (`1`), `error_stddev` (`1`), `seconds_utc`
(`seconds since 00:00:00 UTC on date_yyyymmdd`), integer `date_yyyymmdd` and
integer `qc`. The reader recognizes fill values and requires finite positive
sigma, nonnegative AOD and valid dates/coordinates. `qc != 0`, time-window and
domain failures are counted explicitly. The record cap is 1,000,000 per file;
GSI-side thinning must be disabled (`ithin=0`) and one input reader used.
Physical vectors must use float32/float64 storage; date and QC must use signed
integer storage. Packed vectors (`scale_factor`/`add_offset`) are rejected:
NetCDF-Fortran raw reads and Python automatic unpacking otherwise differ.

Additional provenance fields, such as `maiac_available`, are carried in the
prepared file for diagnostics. They are **not additional independent
observations** and do not automatically modify R or model increments.

## Prepare an isolated overlay

Obtain the original DTC source and build it with a mutually compatible GNU
Fortran, MPI, netCDF-Fortran, BLAS and NCEP library stack. The baseline hashes
must match; no fuzzy patching or silent port to another GSI version occurs.
The real embedded CRTM source version is **v2.3.0**, verified from
`libsrc/crtm/CRTM_Version.inc`. Its historical CMake target/library is misleadingly
named `crtm_v2.2.3`; use the source version, not the library filename, in methods.

From a repository checkout, stage without compiling:

```bash
python scripts/build_gsi_overlay.py \
  --source /path/to/comGSIv3.7_EnKFv1.3 \
  --output /path/to/new-isolated-overlay
```

To compile all seven overlay objects and relink against an existing compatible
**trusted** CMake build:

```bash
python scripts/build_gsi_overlay.py \
  --source /path/to/comGSIv3.7_EnKFv1.3 \
  --build /path/to/gsi-cmake-build \
  --output /path/to/new-isolated-overlay \
  --netcdf-include /path/to/netcdf/include
```

The output directory must not already exist and must be outside the repository,
original source and original build. It contains patched sources, compiler log,
an executable `gsi_gapaod.x`, and local provenance. The script hashes the original
executable, libraries and module files before/after relinking. It never modifies
archived scientific experiments. Local provenance can contain installation paths;
review it before publication.

This is a **source overlay plus relink**, not a demonstrated clean-room build
of every dependency. The script reads the existing CMake linker command and
preserves its dependency order. Do not run against an untrusted build tree.
Compiler-module ABI compatibility and big-endian sequential records matter.
Only the documented GNU toolchain has been tested. Other GSI releases, CRTM
versions, mechanisms, global analyses, 4D-Var and multi-threaded spectral calls
are outside this prototype's tested scope. Use `OMP_NUM_THREADS=1`.

## Runtime configuration and scientific boundaries

The GSI observation-input row is, for example:

```text
OBS_INPUT::
 grid_aod.nc grid_aod cf_rf_oi v.modis_terra 1.0 0 0
::
```

This is only the input row, **not a complete GSI configuration**. Supply the
correct background, analysis time, GOCART `anavinfo`, B statistics and CRTM/fix
files. The aerosol channel table must contain all 20 carrier channels, with
only channel 4 active; the historical tutorial table omits passive channel 20.
Do not mistake a successful process exit for a successful analysis. Check reader
counts, before/after weighted misfit, finite/nonnegative aerosol fields, actual
updates, and all source/coordinate/time/sigma round trips.

The case-study **×50** setting scales dust background-error standard deviations,
not AOD, emitted dust or analyzed mass. It is not hard-coded by this reader and
is not a universal recommendation. Dense observations retain unresolved spatial
error correlations under diagonal R. Reconstructed observations may also share
information with CAMS, so observation/background independence is not established.

Only the explicitly allowlisted aerosol fields should be transferred from GSI
into a pristine WRF restart. GSI can rewrite meteorological fields; whole-file
replacement is therefore unsafe. Validate every non-aerosol restart variable
as unchanged. This package does not automatically launch WRF or overwrite a run.

## Validation ladder

1. Python unit tests check exact patching, hash gates and safe output handling.
2. Isolated GNU compilation/relink checks compatibility with the pinned local
   stack. This does not prove physical accuracy.
3. Synthetic full-GSI checks verify source neutrality, external sigma weighting,
   QC/time/coordinate round trips and rejection of invalid metadata.
4. `integration/tests/test_gocart_550_k.f90` checks positive-profile finite
   differences for 15 GOCART analysis species, including P25, at three RH values
   and three perturbation sizes; verifies restoration of native optics.
5. Real-case AERONET and PM comparisons assess scientific performance separately.

Synthetic tests are not independent atmospheric validation. The finite-difference
test does not cover all clipping/non-differentiable points. No concurrent
shared-spectrum use or arbitrary product compatibility is certified.

### Reproduce the optional full-GSI smoke test

`integration/tests/external-inputs.json` lists external archive URLs, member names
and **locally calculated** hashes. These are not publisher signatures. Download,
inspect and extract the archives yourself; the prototype does not execute remote
scripts or download large datasets. Use the DTC June 3, 2012 tutorial background,
the archived GSI fix files, CRTM 2.3 Big_Endian coefficients, and the separately
verified official MODIS **ODAS** TauCoeff files. Other inputs fail the hash gates.

```bash
python scripts/run_gsi_fixture.py \
  --source /path/to/comGSIv3.7_EnKFv1.3 \
  --background /path/to/chemdata/bk/wrfinput_d01_2012-06-03_18:00:00 \
  --coeff-dir /path/to/CRTM_v2.3.0/Big_Endian \
  --tau-dir /path/to/official/ODAS/Big_Endian \
  --gsi-exe /path/to/new-isolated-overlay/gsi_gapaod.x \
  --output /path/to/new-synthetic-test \
  --product cf_rf_oi --run
```

Without `--run`, this only stages inputs. With `--run`, at most 600 seconds of
4-MPI GSI are allowed; no WRF forecast is launched. The mutable background is
copied, never linked. The fixture contains 12 artificial records: three accepted
(including valid zero AOD), one QC rejection, one time rejection, one spatial
rejection and six invalid/missing-value rejections. This is **not actual
Gap-Filled AOD, CAMS or MAIAC observational data**. A successful run checks
source/time/value/external-sigma round trips, nontrivial finite/nonnegative
aerosol updates, and unchanged source inputs. `verification.json` reports results;
it also lists GSI meteorological writeback changes, which must not be copied
wholesale into a WRF restart.

Repeat into separate new directories with `--product cams`, `--product maiac`,
or `--sigma-scale 2`. Identical numerical inputs should yield identical analyses
regardless of source label. Doubling sigma should divide nominal inverse-variance
weight by four. `--invalid-case units` (also `source_mismatch`, `wavelength`,
`real_gate`) explicitly checks the corresponding rejection rather than treating
an arbitrary process failure as a successful test. Additional `packed` and
`floating_qc` cases verify rejection of inconsistent numeric representations.

To compile and run the bounded optical derivative check, add
`--optics-coeff-dir /path/to/prepared-coefficients` to a **new** overlay build.
The directory must contain all required matching CRTM files, including the ODAS
MODIS TauCoeff. A staged smoke directory can also serve as that directory.
Inspect `optics_test.log` and `overlay_provenance.json`; the success marker is
`GOCART_550_15_SPECIES_FINITE_DIFFERENCE_AND_RESTORE_PASS`.

## Upstream rights and attribution

The archived DTC 3.7 package inspected here has no top-level license file. The
[NCAR RAL community-GSI page](https://ral.ucar.edu/solutions/products/gridpoint-statistical-interpolation-gsi)
describes community GSI as public-domain software, but discusses an older release.
The [current NOAA GSI repository](https://github.com/NOAA-EMC/GSI/blob/develop/LICENSE.md)
uses LGPL-3.0; that current license should not silently be substituted for the
historical distribution's terms. The integration bundle therefore contains only
small attributed patches, hash requirements and original adapters, not a
relicensed GSI distribution. Keep all upstream prologs/notices in staged sources.

The repository license applies only to original contributions, not to upstream
GSI, CRTM, NCEP libraries, WRF, coefficients, background statistics or observation
products. Obtain these separately under their own terms; do not redistribute a
linked binary/data bundle without checking the applicable notices and obligations.
This prototype makes no blanket claim to own or relicense third-party components.
