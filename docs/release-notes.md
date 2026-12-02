# v0.1.0a1 — research prototype

First public alpha of GSI-GapAOD.

- Installable Python package and CLI for explicit AOD/sigma staging, validation,
  availability-conditioned GSI departures, compatible cycle aggregation and
  aerosol-only restart transfer.
- Exact-hash, seven-object GSI 3.7 / CRTM 2.3.0 overlay and opt-in bounded
  synthetic GSI/optical regression tools; external dependencies acquired separately.
- Synthetic examples, automated Python tests, input provenance and scientific
  interpretation notes. Gap-Filled AOD is the display name; `cf_rf_oi` remains
  the stable technical identifier.
- No WRF experiments, credentials, compiled model binaries or large data
  archives are included or overwritten.

This is not a new variational solver or a turnkey WRF installation. The public
Python checks do not require GSI; full-GSI checks require the separately
obtained pinned source/build and coefficient files. Dense inputs currently
use a candidate diagonal error model, daily products have representative time
semantics, and diagnostic misfit reductions are not independent forecast skill.

See `docs/validation.md`, `docs/gsi-integration.md`, and `THIRD_PARTY_NOTICES.md`
before applying the prototype to another study. No software DOI is assigned.
