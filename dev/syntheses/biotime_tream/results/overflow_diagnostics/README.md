# Source of the "overflow" in the change models (`10_overflow_diagnostics.R`)

Three affected fits were refitted one at a time with exactly the inputs of `07_models.R` (model unchanged, no regularisation, nothing else refitted) and traced through the fit, the spline features, the inverse link and `st_contributions()`.

| Example | Sites | Years | Combinations | Rows flagged extreme | G_env | Observed A |
|---|---|---|---|---|---|---|
| BioTIME 421, incidence, q = 2 | 65 | 2 | 100 | 100% | 1.5e159 | 0.49 |
| BioTIME 459, incidence, q = 2 | 42 | 3 | 300 | 100% | 1.4e113 | 0.66 |
| TREAM Germany_3, relative abundance, q = 2 | 3 | 16 | 178 | 11% | 2.1e81 | 0.41 |

## Where it is not
* **Not the fit to the data**: all 12 part fits converged, none is saturated, and the fitted means under the observed conditions are never extreme (`mu1` never exceeds twice the largest observed value; the largest linear predictor is below zero in every part; `fitted_values_by_part.csv`).
* **Not a floating-point overflow of exp()**: the largest linear predictor reached is 371 (exp(709) is the limit), so the values are astronomically large but finite. The word "overflow" is misleading; the package flags a row as extreme when a fitted mean exceeds twice the largest observed value.
* **Not the contribution formula**: `e = d * mu0 * expm1(d) / d` is exact and finite in all rows of the three examples; it only transmits the size of `mu0`.

## Where it is
1. **Fitted coefficients inflated by aliasing.** In each example the largest coefficients come in pairs of almost perfectly correlated columns that cancel each other in the data (`collinearity_of_largest_coefficients_LD.csv`):
   * BioTIME 421 (one pair of years): the initial precipitation spread feature `precipitation:S3` and its change `precipitation:dS3` are correlated -1.000 and get +88.8 and +88.8 (standardised). With only two dates the final value is almost constant, so the change is the negative of the initial value and the two terms cancel.
   * BioTIME 459: `temperature_max:S1` and `temperature_max:dS1`, r = -0.983, coefficients +91.5 and +102.4.
   * TREAM Germany_3 (3 sites): the land-cover features of three sites are exactly collinear with each other and with the geography terms (`agriculture_cover:S2` with `agriculture_cover:S3`, r = 1.000; condition number of the design 7e15, numerically singular), giving standardised coefficients of -9,160, +4,210, +2,480, -2,200 and a latitude coefficient of +1,540.
   The unpenalised fit is free to send such pairs to large opposite values because only their sum is identified; the fitted means stay correct.
2. **The counterfactual breaks the cancellation.** `st_contributions()` evaluates every combination with no environmental change by removing the change terms (`dP`, `dS1`-`dS3`) and keeping the initial terms. When a change term is aliased with an initial term, removing one half of the pair removes a large term that was cancelling, so the linear predictor jumps: the change part `dt` reaches -375 (BioTIME 421), -265 (BioTIME 459) and -193 (Germany_3), and the no-change linear predictor reaches +371, +264 and +190.
3. **Extrapolation adds to it in some cases.** "No change" is outside the observed range of some change features: in BioTIME 421 temperature increased in every combination (`temperature_max:dP` from 2.47 to 3.44) and precipitation decreased in every combination (-4.45 to -3.41); in BioTIME 459 temperature increased everywhere (2.18 to 4.81) (`feature_ranges_*.csv`). The no-change point is then outside the data even without aliasing. The spline features themselves are not extrapolated (all initial positions are inside the basis built from the same data).
4. **The inverse link turns this into absurd values.** exp(371) is about 1e161, so the no-change fitted means, and the contributions computed from them, are many orders of magnitude above the data, and summing them gives G_env up to 1e159.

## Conclusion
The exact source is the combination of (1) aliased, unpenalised coefficients for initial and change features (and, with very few sites, singular designs involving geography), and (2) a counterfactual that removes only the change terms, sometimes to a point outside the observed range of change; the log link then amplifies the jump. The observed-condition fits are sound; the environmental contributions of these fits are not interpretable. The problem is predictable from the design: few pairs of dates (2-3 years), few sites, or predictors that change in the same direction in every combination. No change was made to the model.
