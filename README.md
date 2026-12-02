# GSI-GapAOD

A research prototype for bringing **CAMS, MAIAC and Gap-Filled AOD** into a
specific regional GSI/WRF-Chem aerosol workflow, while preserving the product's
values, supplied uncertainties and provenance.

**Status: alpha.** This is not a new 3DVar solver, a replacement for GSI, or a
turnkey WRF installation. Python examples run without GSI. The optional Fortran
overlay targets a hash-pinned DTC GSI 3.7 source/build with CRTM **2.3.0**. The
historical application used WRF-Chem 4.7.1, GOCART chemistry option 300.

## What another researcher can use

| Component | Purpose |
| --- | --- |
| `prepare` / `validate` | Convert an explicitly described NetCDF AOD grid and supplied per-pixel sigma into a checked observation-vector contract. No implicit 90 km thinning or invented uncertainties. |
| GSI overlay | Read the three supported source identities and apply the scoped 550 nm aerosol forward/Jacobian path. Preserve the original solver and upstream attribution. |
| `diagnose` / `summarize` | Match input pixels to before/after GSI diagnostics; verify time, AOD and sigma; partition departures by MAIAC availability, land/sea and optical load. |
| `transfer` | Copy a pristine WRF restart and transfer only 15 specified GOCART aerosol fields, checking that every other variable and attribute stays exact. |
| Tests and synthetic example | Exercise valid and invalid inputs without downloading satellite data or starting a forecast. |

The gap-origin diagnostic answers **where the analysis fits the supplied product**.
It does not measure causal observation impact, independent information content,
or forecast skill. See [the mathematical interpretation](docs/method.md).

## Quick start

Python 3.11+ is required. Use a new environment rather than changing a working
WRF/GSI installation.

```bash
git clone https://github.com/PolarMeteorology/gsi-gapaod.git
cd gsi-gapaod
python -m venv .venv
source .venv/bin/activate
python -m pip install -e ".[test]"
python -m pytest
python examples/synthetic.py --output demo-output
gsi-gapaod --help
```

The example writes small **synthetic** files to a new directory; it does not
reproduce the April 2012 forecast or establish scientific improvement.

### Your own observations

Prepare a JSON configuration using [the schema documentation](docs/schema.md).
Supply AOD at **550 nm**, its matching standard-deviation field, explicit UTC
time semantics, source QC rules and source identity. No spectral conversion,
uncertainty estimation, land/sea removal or temporal inference is automatic.

```bash
gsi-gapaod prepare my-config.json observations.nc --report preparation.json
gsi-gapaod validate observations.nc
```

`maiac` and `cf_rf_oi` real-product adapters currently describe daily composites
at a **representative 12 UTC time**, not an actual satellite overpass. `cams`
uses verified instantaneous time. `cf_rf_oi` is the stable legacy identifier;
the displayed product name is **Gap-Filled AOD**.

### Analysis diagnostics

The source file additionally needs `maiac_available` and `nearest_wrf_land`
flags. The former is an availability mask, not proof that the product equals
raw MAIAC at those pixels. Point `diagnose` at an existing GSI cycle directory:

```bash
gsi-gapaod diagnose observations.nc gsi-cycle --report diagnostics.json
gsi-gapaod summarize day16-d02.json day17-d02.json --report pooled-d02.json
```

The parser intentionally supports only this package's archived big-endian
`pe*.grid_aod_*_01` / `*_03` format. Missing or inconsistent records fail rather
than being silently discarded. Identical MPI halo duplicates are removed only
after an unambiguous match to source pixels. Do not pool nested domains into
one purported independent sample.

Pooling is deliberately restricted to an identical source-coordinate grid,
compatible policies and diagnostic headers. Day-varying MAIAC coverage can fail
that restriction; this version does not automatically align or pool those
different samples. Individual-cycle diagnostics remain available.

### Restart transfer

```bash
gsi-gapaod transfer pristine-wrfrst gsi-cycle/wrf_inout new-wrfrst --report transfer.json
```

The output must not exist. Times, horizontal coordinates, dimensions, types
and units must match. This verifies a file-level transfer, not a subsequent WRF
forecast. Keep the original restart. Do not replace it with `wrf_inout` wholesale.

Data and JSON reports are separate files, not a filesystem transaction. If
report publication fails after a valid data output is published, that data file
may remain. Inspect the error/output; do not overwrite it blindly on a retry.

## Optional GSI integration

Use the [pinned integration instructions](docs/gsi-integration.md). The repository
does not redistribute GSI/WRF source trees, executables, compiled libraries,
CRTM coefficient files, or research input archives. A compatible **already
built** GSI installation is required for the overlay/relink helper. This is not
a verified from-scratch installer for arbitrary compilers or GSI releases.

The Python wheel contains the Python package. Clone the repository or obtain
the source distribution for `integration/`, scripts, tests and examples.

## Scientific scope and limits

- The solver remains established GSI aerosol 3DVar; see
  [Pagowski et al. (2014)](https://doi.org/10.5194/gmd-7-1621-2014).
- Full native-grid input means **no additional thinning of the supplied product**.
  It does not restore missing observations or turn a 0.05° product into raw
  1 km satellite retrievals. Dense pixels can have correlated errors.
- The current real-data reader uses a **candidate diagonal R**, not a spatially
  correlated or fully validated gap/ocean uncertainty model.
- Historical “×50” experiments multiplied **dust background-error standard
  deviations** by 50 (variance by 2500), not AOD or emissions. This is an
  exploratory setting, not a newly calibrated physical parameterization.
- Comparing products also changes coverage, resolution and time representation.
  A gap-mask partition cannot isolate the causal benefit of gap filling.
- No general superiority of Gap-Filled AOD is assumed. Its performance can
  differ between high- and low-loading conditions and between AOD and surface PM.

See [validation scope](docs/validation.md), [research claims](docs/research-claims.md)
and [third-party notices](THIRD_PARTY_NOTICES.md).

## Reproducibility boundary

This release provides reusable code and synthetic fixtures for **observation
staging → GSI integration/diagnostics → aerosol-only restart transfer**. It does
not contain the original gap-filling training/production pipeline or the full
meteorological, emission and station archives. The original full-field product
archive is not retained locally; staged event observations and GSI diagnostics
are retained. Accordingly this is **not** a complete public reproduction of the
April 2012 paper experiment from raw satellite data.

## Citation and contribution

Use [CITATION.cff](CITATION.cff) and the exact release/commit when citing software.
No DOI has been assigned to this prototype. Cite upstream GSI, WRF-Chem, CRTM and
each data product independently. Report issues with small synthetic examples,
versions and sanitized metadata—not passwords, credentials or giant model files.

Original project contributions are BSD-3-Clause licensed. Upstream rights and
notices remain separate; see [LICENSE](LICENSE) and
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
