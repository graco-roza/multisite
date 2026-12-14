# Random-budget spot check on larger simulated communities

This follows the [initial information-budget benchmark](../README.md) using four new regular two-predictor communities with 60 species. The first two communities have 140 sites, and the next two have 180 sites. We tested order three with the frozen safety multiplier of 0.5, 4,096 draws per pilot, a 0.05-logit-unit tolerance and the existing 262,144-draw experimental limit. All fits use linear position, nonlinear spread and `ridge = 0`. No empirical data were used.

We checked each exact population reference before fitting at the forecast. Each reference used the same complete population from two different optimisation starts, a cold start and an initial fit from 20,000 random groups. Both exact fits had to converge and agree within 0.005 logit units on every position and spread contrast. The largest reference discrepancy across all four communities was **0.0000143**. The forecast was smaller than the population and within the experimental limit in every case.

| Sites | Seed | Possible combinations | Recommended random draws | Fits within 0.05 logit units | Largest observed deviation |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 140 | 810201 | 447,580 | 87,686 | 5/5 | 0.0454 |
| 140 | 810202 | 447,580 | 94,090 | 2/5 | 0.0664 |
| 180 | 810203 | 955,860 | 133,092 | 5/5 | 0.0467 |
| 180 | 810204 | 955,860 | 201,005 | 3/5 | 0.0774 |

All 20 random fits converged. **15 of 20** met the tolerance on every effect. Two failures exceeded tolerance for position alone, two for spread alone, and one for both. The community-weighted pass rate was 75%, with an approximate cluster-level interval of 30%–95% from four communities. The spot check falls short of the desired 90% empirical pass rate, even with numerically stable references. It covers regular, two-predictor communities at order three and uses the frozen calibration throughout.

The complete check took about 22 seconds with one R process. Diagnostic calls took about 0.03 seconds each and performed zero fits.

Run the script from the repository root with the package installed at commit `45661fa` or later.

```sh
VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 Rscript \
  docs/adaptive-sampling/information-budget/larger-communities/run.R
```

[Exact-reference checks](reference.csv), [sampling forecasts](plan.csv), and [random-fit results](fits.csv).
