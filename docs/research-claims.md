# Research contribution: what can and cannot be claimed

## Defensible software contribution

This prototype packages a source-aware, uncertainty-preserving interface for
three supplied gridded AOD products into a pinned regional GSI/WRF-Chem
configuration. It combines explicit time/coverage provenance, a scoped 550 nm
aerosol operator integration, auditable before/after departures, and a guarded
aerosol-only restart handoff. Synthetic and real-record checks document what
the interface actually preserves.

The availability-conditioned diagnostic connects a gap-filled input's spatial
coverage to its fitted departures. It can help another researcher determine
whether gap locations reached GSI, whether the expected sigma was used, and
how behavior differs across availability, surface and loading groups. The
algebraic decomposition itself is simple; the contribution is its traceable
implementation and application, not a claim to have invented residual analysis.

Suggested manuscript wording:

> We developed an openly documented, source-aware integration prototype for
> assimilating native-grid CAMS, MAIAC and gap-filled AOD in a common GSI–WRF-Chem
> configuration. The workflow preserves per-pixel uncertainty and processing
> provenance and provides availability-conditioned departure diagnostics to
> distinguish fitting behavior at MAIAC-observed and missing locations.

Use “developed” only for the components released here. State the tested versions
and distinguish this software release from the scientific event experiment.

## Do not claim

- The first assimilation of AOD, MAIAC or satellite aerosol data in WRF-Chem.
- A new GSI 3DVar algorithm merely because the input reader is custom.
- A new optimal covariance model because a dust sigma multiplier was changed.
- Native input pixels are statistically independent.
- A gap-group misfit reduction is a causal forecast impact or observation FSOI.
- Gap-Filled AOD is universally superior or constitutes ground truth.
- A complete raw-data-to-paper reproduction when the full input archive is not
  supplied and the original full-field product archive is no longer retained.
- Public GitHub availability or a DOI alone establishes scientific novelty.

The scientific hypothesis remains conditional: using a gap-filled product may
improve some high-aerosol-event forecasts while degrading lower-loading cases.
Quantify this with held-out observations and uncertainty on the actual sample.
The existing case has already been inspected during method development, so it
must not be relabeled a never-seen final test set. No multi-event generalization
or exhaustive “first in the literature” claim is established by this release.
