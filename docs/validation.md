# Validation record and limits

The alpha release was checked on Linux x86_64 on 2 December 2026. Tests are
separated deliberately: passing an interface test is not proof of atmospheric
forecast skill.

Release checks: **83 Python tests and 19 subtests passed**, **12 bounded full-GSI
synthetic cases passed**, and the separate 550 nm optical derivative/restoration
test passed. Machine-readable, path-sanitized Fortran evidence is in
[`integration/validation_20261202.json`](../integration/validation_20261202.json).

## Portable Python tests

Tests cover native-grid conversion, unchanged supplied values/sigma, valid zero
AOD, QC and extent accounting, units, dimension order, date/time semantics,
source identity, packing restrictions, unsafe destinations, exact aerosol-only
restart transfer, strict Fortran records, halo duplicates, ambiguous/missing
matches and compatible pooled statistics. Invalid inputs must fail explicitly.

A clean Python 3.12 environment was installed from the declared dependencies
and tested with warnings treated as errors. See
[`environments/python312-linux-validated.txt`](../environments/python312-linux-validated.txt)
for that dependency set. An older inherited scientific environment also passed
functional tests but emitted a NumPy/netCDF binary-compatibility warning; the
clean environment is the recommended reference. This is not cross-platform
certification or a promise that every future dependency version will work.

The standalone synthetic example generated 11 valid AOD records and an exact
aerosol-only transfer on a small invented grid. It does not run GSI or WRF and
does not generate a physically validated atmospheric analysis.

## Pinned Fortran integration

All seven overlay objects were compiled and relinked against the separately
installed DTC GSI 3.7/CRTM 2.3.0 GNU toolchain in a new directory. Original build
libraries, modules and executable were hash-checked as unchanged. This does
**not** demonstrate a new from-scratch build of GSI and all dependencies.

The separate bounded full-GSI fixture uses a DTC June 2012 tutorial background,
not the April 2012 event. Its explicit false/valid inputs test reader acceptance,
QC/time/domain rejection, source/value/sigma round trips, source-label neutrality,
and the expected inverse-variance response to doubling sigma. Optics derivatives
are tested separately. Reproduction requires the external files listed in
[`integration/tests/external-inputs.json`](../integration/tests/external-inputs.json).
The public CI workflow tests the Python components only, not this external GSI
installation.

## Read-only checks on retained event files

- All **30 staged observation files**, covering three products, five dates and
  two domains, passed the input contract checks (6,638,107 total records).
- All **10 Gap-Filled analysis cycles** passed source-to-diagnostic matching.
  Across 20 background/analysis summaries, accepted counts exactly matched the
  archived audits; RMSE and weighted misfit matched at relative tolerance 1e-12.
- On 18 April, the inner-domain source counts were Gap-Filled 108,172,
  MAIAC 29,064 and CAMS 474. These are different native product grids/coverage,
  not equal independent-observation counts.
- Domains were aggregated separately. The five inner-domain cycles contain
  540,860 observation-cycle records; 383,082 (70.83%) are at MAIAC-missing
  locations. Repeated pixels across time are not independent samples.

These checks use retained local observations and GSI diagnostics. They are not
publicly reproducible from this repository alone: the event archives are not
distributed. The frozen forecasts were neither rerun nor altered to perform
these checks. Tests of new defensive schema guards use new synthetic fixtures,
not rewritten historical observations.

## Scientific verification remains a separate layer

The event work compares CONTROL, MAIAC, CAMS and Gap-Filled experiments using
AERONET AOD and surface PM, not the assimilated product as truth. Product ranking
depends on metric, loading and forecast/analysis phase. The AERONET regional
sample must not be advertised as a dense Turkey-specific network: the inner
domain has only one matched AERONET record in this case. High-AOD strata are very
small. Surface PM2.5 coverage and historical station metadata also require care.

2012 was excluded from fitting candidate observation errors, but the event has
been inspected during development and parameter selection. This is not a
pristine untouched holdout. The B multiplier is exploratory, dense R remains
diagonal, and daily representative times are approximations. The software
release establishes traceability and interface behavior, not general forecast
superiority, causal gap-filling benefit or a final uncertainty calibration.

## How to repeat

```bash
python -m pip install -e ".[test]"
python -m pytest -q
python examples/synthetic.py --output new-demo-directory
```

For external full-GSI and optical derivative checks, follow
[gsi-integration.md](gsi-integration.md). Always use a new isolated directory;
do not run the fixtures inside an operational or archived experiment.
