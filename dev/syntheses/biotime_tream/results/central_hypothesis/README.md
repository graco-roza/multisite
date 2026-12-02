# Central hypothesis: negligible directional change does not necessarily mean weak environmental influence (`17_central_hypothesis.R`)

Initial assessment with the existing fits: no refitting, no new predictors, no formal tests. Effect sizes come with 95% bootstrap intervals (resampling metacommunities) and are compared with permutation benchmarks for the mathematical structure.

**Fits**: every numerically stable fit (successful, finite, at most 0.1% extreme combinations; a numerical criterion set before this analysis, not based on the quantities studied). Four-predictor models at orders 2, 3, 4 (BioTIME 110, 89, 73 incidence and 108, 89, 64 relative abundance; TREAM 31, 27, 25 and 28, 23, 19), human land-cover models at order 2 (BioTIME 118, 116; TREAM 32, 30). The cross-order matched set is a sensitivity analysis. No metacommunity was excluded on its results.

**Quantities**:
* `|N|`: observed directional change. `A`: observed gross change; `|N| <= A` by construction.
* `G_env`: gross environmental contribution.
* `K_total = G_env - |net_env|`: absolute compensation. `K_total / G_env`: proportional compensation.
* The same quantities divided by `A`.

## Mathematical structure and benchmarks
1. **Scale.** `G_env`, `|N|` and `K_total` all grow with the overall amount of change `A`, so they are positively associated even without any ecological link. Benchmark: permute `G_env / A` among fits and multiply back by each fit's own `A`.
2. **Shared denominator.** `|N| / A` and `G_env / A` share `A`, a classical source of spurious ratio correlation. Benchmark: permute `G_env` among fits and divide by each fit's own `A`. In these data the benchmark correlation is close to 0 (-0.06 to 0.15).
3. **Compensation is partly structural.** `K_total / G_env = 1 - |net_env| / G_env`. Where the model reproduces part of `N`, `|net_env|` shrinks with `|N|`, so proportional compensation rises at small `|N|` for any `G_env`. Benchmark: scale benchmark for `G_env` with each fit's own `net_env`, which expects a negative association (-0.30 to +0.21).
4. **Selection.** The lowest `|N|` quartile is selected for tiny `|N|` (median `|N| / A` about 0.005-0.02), so "G_env exceeds |N| there" is almost guaranteed and is not evidence on its own.
5. **No noise floor.** `G_env` is a fitted in-sample quantity. Even predictors unrelated to the communities give a non-zero `G_env`, and the existing fits contain no reference for how large it would be by chance.

## Results
* **Gross environmental contributions shrink with directional change in BioTIME, beyond structure (negative result for the strong hypothesis).**
  * The rank correlation of `|N|` with `G_env` is 0.30-0.49 (95% intervals all above 0), above the scale benchmark in 6 of 8 BioTIME groups. Normalised `|N| / A` with `G_env / A` gives 0.26-0.39, above the shared-denominator benchmark in all 8.
  * Metacommunities in the lowest `|N|` quartile have a median `G_env` of 20-44% of that in the highest quartile, lower than the scale benchmark expects in 3 of 8 groups and within it in the rest.
  * In BioTIME, near-zero directional change therefore goes with weaker fitted environmental contributions than strong directional change, more than the decomposition's structure implies.
  * The human land-cover models and the matched set give the same picture.
* **TREAM: no association can be resolved.** `|N|` and `G_env` are not associated beyond the benchmarks in any TREAM group (rank correlations -0.26 to 0.43, intervals wide, n = 19-32). The low/high-quartile ratio of `G_env` is about 1.5 for incidence and 0.3-0.8 for relative abundance, with intervals that include 1 throughout.
* **Compensation does not increase towards negligible directional change (negative result).**
  * The structural benchmark expects proportional compensation to rise as `|N|` falls. Observed rank correlations of `|N|` with `K_total / G_env` are -0.05 to 0.25 in BioTIME, above the benchmark in 6 of 8 groups: compensation is flat or slightly lower at small `|N|`.
  * Differences between the lowest and highest quartiles are -0.20 to +0.04 in BioTIME and -0.15 to +0.38 in TREAM, with intervals including 0 in all but one group.
  * The structural tendency is offset by the smaller `G_env` at small `|N|`.
* **What remains (weak form).** In the lowest `|N|` quartile, the fitted gross environmental contribution is still non-zero (median `G_env / A` 0.02-0.13) and exceeds `|N|` in 83-100% of metacommunities. Because of points 4 and 5, this does not show that the environmental influence is substantial: it shows that the models attribute some environmental change to these metacommunities, by an amount whose chance level is unknown.

## Conclusion
With the existing fits, the central hypothesis is not supported in its strong form:
* BioTIME metacommunities with negligible directional change have weaker, not comparable, fitted environmental contributions, beyond what the decomposition's structure produces;
* compensation does not increase towards negligible change;
* TREAM is uninformative at its sample size.

Only the weak form remains: negligible directional change coexists with non-zero fitted environmental contributions that mostly cancel. Whether those contributions exceed chance cannot be assessed without a noise-floor reference, so it is not established either.

## Before any temporal validation
Because the hypothesis is not supported, no temporal validation is specified as a confirmation step. The weak form could only be evaluated after two prerequisites, both requiring new model runs:
1. **A noise-floor reference for `G_env`.** Refit each stable metacommunity with the environmental time series permuted among years within sites (breaking the link between environmental change and community change while keeping each site's environmental distribution), and compare observed `G_env` with that distribution.
2. **A temporal hold-out.** Fit on the earlier part of each series and predict the pathway parts of the later contrasts, checking whether fitted contributions in low-`|N|` metacommunities predict change out of sample.

Both should be pre-registered here before running, with the same stable-fit criterion and no selection on results.

## Files
* `fits_with_quantities.csv`: all fits with the quantities, stability and matched flags.
* `effect_sizes_and_benchmarks.csv`: for every set, model, dataset, dimension and order, each effect size with its bootstrap interval, the benchmark mean and 95% range, and whether it lies beyond the benchmark.
* `quartile_summaries.csv`: lowest versus highest quartile, with medians, IQRs and n.
* `figure_gradient_Genv_and_compensation.png`: publication figure: a, `G_env` along `|N|`; b, proportional compensation along `|N|`; points are fits, lines are medians of `|N|` quintiles.
* `figure_effect_sizes_vs_structure.png`: effect sizes with intervals against the structural benchmarks.
