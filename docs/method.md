# Method and interpretation

## Established assimilation, explicit product interface

The underlying variational problem is the established GSI formulation:

\[
J(x)=\tfrac12(x-x_b)^T B^{-1}(x-x_b)
    +\tfrac12[y-H(x)]^T R^{-1}[y-H(x)].
\]

GSI-GapAOD supplies observation values, their declared errors and metadata to
that system. It does not introduce a new minimizer or derive a new B or R.
Aerosol assimilation in GSI coupled to WRF-Chem predates this project; an
important reference is [Pagowski et al. (2014), GMD 7,
1621–1627](https://doi.org/10.5194/gmd-7-1621-2014).

The observation contract carries latitude, longitude, UTC date and seconds,
550 nm AOD, supplied standard deviation, source QC, stable source identity and
processing provenance. Pixel selection must be explicit. Preparation never
changes an eligible pixel's sigma to obtain a desired analysis.

The optional pinned overlay scopes its wavelength handling to grid-AOD aerosol
calls and their derivative path. Compatibility and numerical regression tests
are separate from a claim of new radiative-transfer physics.

## Availability-conditioned departure decomposition

For source pixel i, define observation-minus-model departures

\[
d_i^b=y_i-H_i(x_b),\qquad d_i^a=y_i-H_i(x_a).
\]

Let G identify a group (MAIAC available/missing, nearest-model land/sea, high/low
supplied AOD, or their intersections), and C contain records accepted in both
the background and analysis diagnostic iterations. The package reports

\[
Q_G^{b,a}=\tfrac12\sum_{i\in G\cap C}(d_i^{b,a}/\sigma_i)^2,
\quad \rho_G=(Q_G^b-Q_G^a)/Q_G^b,
\]

where the reduction fraction is undefined when the initial misfit is zero.
Negative reductions are retained. Acceptance counts for each iteration are
also reported independently so QC changes cannot masquerade as improvement.
RMSE is pooled from sums of squared departures, not by averaging cycle RMSEs.

These quantities are the **diagnostic diagonal-R squared departure contribution**.
They need not equal the solver's complete reported objective, which can include
background terms, QC and other implementation-specific weighting. A lower
in-sample misfit is not independent evidence of a better forecast.

The nominal precision share is

\[
p_G=\frac{\sum_{i\in G}\sigma_i^{-2}}
           {\sum_i\sigma_i^{-2}}.
\]

This is an accounting quantity under the supplied diagonal-error assumption,
**not** an independent-observation fraction, posterior uncertainty reduction,
DFS, FSOI or causal attribution. A dense region with correlated errors can have
large nominal precision without the implied independent information.

`maiac_available=0` means raw MAIAC was unavailable at that product pixel.
`maiac_available=1` does not assert that the reconstructed product retained the
raw observation unchanged. Availability alone does not identify a gap-filling
treatment effect. That would require a controlled experiment not performed by
this diagnostic tool.

## Important application choices

- Historical assimilation was at 12 UTC on 16–20 April 2012, with a 15 April
  spin-up and 15/5 km nested WRF-Chem domains.
- CAMS instantaneous and MAIAC/Gap-Filled daily representative timestamps are
  distinct assumptions, not equivalent observing schedules.
- Land and sea are retained where the input product is valid. The land/sea
  diagnostic flag comes from the nearest WRF cell; it is not a new coastline.
- For B = D C D, scaling the dust entries of D by 50 scales corresponding
  dust variances by 2500. It does not multiply aerosol mass or retrieved AOD
  by 50 and is not an optimization derived from the station data.
- Aerosol-only restart transfer updates `sulf`, `BC1`, `BC2`, `OC1`, `OC2`,
  `DUST_1`…`DUST_5`, `SEAS_1`…`SEAS_4` and `P25`. AOD alone does not uniquely
  determine the vertical distribution or species partition; model background
  and covariance assumptions matter.

## Interpretation outside this case

Hold station verification separate from assimilated-observation departures.
Report analysis-time and forecast-time performance separately, with common
verification samples across experiments and loading strata declared in advance
where possible. Differences in native product coverage should be reported, not
hidden by describing all products as interchangeable independent observations.
