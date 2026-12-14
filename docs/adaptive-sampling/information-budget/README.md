# A model-free MS-GDUM sampling budget

The diagnostic estimates how many uniform combination draws are needed to stabilise environmental effects on a fixed pool of sites. It calculates a weighted intercept-only working probability and the empirical covariance of the group scores. A sandwich approximation combines that covariance with working binomial information. Contrasts cover the full observed predictor gradient for each linear position term and the fitted I-spline basis for spread. The diagnostic performs zero model fits. If `v` is the largest estimated per-draw contrast variance, the forecast is `ceiling(safety * qnorm((1 + level) / 2)^2 * v / tolerance^2)`, with the pilot size as a floor. It uses the larger forecast across two pilots.

The independent combination draw is the unit of numerical variation. The working normal probability is pointwise and does not guarantee simultaneous accuracy across all terms. The diagnostic treats the spread coefficients as unconstrained when computing the working covariance. Model fits used in validation retain the nonnegative monotonicity constraints. The coefficient-based triangle bound is archived alongside the direct contrast forecast.

## Simulation and validation

The generator creates 80 sites and 60 taxa with heterogeneous occupancy, environmental niches and a few generalists. A and B have two predictors. C and D have five predictors, including correlated gradients and a fifth predictor with no direct ecological effect. B and D use sparser communities. Every retained site has a positive abundance total.

The 20 development and 20 independent communities come from disjoint seed blocks. Each is evaluated at orders 2, 3 and 6. Every diagnostic uses two independent pilots of 4,096 draws, a 0.05 logit-unit tolerance, a working normal level of 0.95 and exact enumeration disabled. All models use linear position, nonlinear I-spline spread and `ridge = 0`. Independent repetitions are nested within each random sampling path. The exact reference is fitted once at orders 2 and 3. Order 6 uses four independent 262,144-draw reference fits. A reference is unresolved if a fit fails or if any curve from an approximate reference differs from its consensus by more than 0.025 on the evaluation grid.

The maximum absolute error of any environmental transformation is the primary outcome. Linear position is anchored at the lower end of each environmental gradient. Spread uses 101 common grid points. The validation keeps a 262,144-draw resource limit. Requested budgets above it are unavailable unless the complete population fits within that limit. The limit is external to the diagnostic. Common-combination D² and RMSE are secondary fit summaries within the observed metacommunity.

The calibration rule chooses the smallest tested global multiplier for which the development success rate reaches 90% in both the whole evaluable sample and the random-only sample. The number of evaluable conditions must cover at least as many conditions as the original recommendation. Rates weight independent simulation communities equally, with approximate Wilson intervals applied to the community-level mean pass fractions. Exact fits are counted separately from random fits in the interpretation. The calibration is frozen before the independent seed block runs.

## Results

### Development and calibration

At the original safety multiplier of 2, the requested budget led to exact enumeration for all 40 order-2 and order-3 conditions. All 20 order-6 forecasts exceeded the random-draw limit at the recommended budget. At 0.1 times the original forecast, 14 of 25 random fits passed across five communities. At 0.25 times the original forecast, 14 of 15 passed across three communities. The latter was the first candidate that met the calibration rule, setting the safety multiplier to **0.5**. Its approximate 95% community-level interval for the random-only success rate was **38%–100%**. The calibration evidence was sparse because most lower-order conditions already favoured exact enumeration.

### Independent validation

| Order | Median forecast | Conditions that enumerated at the forecast | Conditions that used random draws at the forecast | Conditions unresolved at the forecast |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 101,978 | 20 | 0 | 0 |
| 3 | 321,580 | 19 | 1 | 0 |
| 6 | 5,725,120 | 0 | 0 | 20 |

The single order-3 random-sampling condition at the calibrated budget passed in all five repetitions. Those repetitions represent **one independent community**. The approximate community-level interval is **21%–100%**, so this benchmark does not establish a 90% random-sampling reliability rate. The other 39 adjudicable conditions at the forecast were exact fits. Their success follows from using the same complete combination population for the fit and reference.

Below the calibrated budget, the independent order-3 random-only pass rate rose from **1 of 75 fits at 0.1 M** across 15 communities to **13 of 50 at 0.25 M** across ten and **17 of 25 at 0.5 M** across five. These points involve progressively smaller sets of communities because more conditions enumerate exactly as budgets grow. The median forecast was 32 times the smallest tested sufficient count at order two and 3.9 times at order three. These ratios reflect the tested grid and the availability of exact enumeration.

No order-6 reference met the agreement requirement in either cohort. In independent validation the median largest reference deviation was 0.057 logit units in regular two-predictor communities and 0.573 in sparse five-predictor communities. Across both cohorts, 38 of the 40 order-6 conditions would remain unresolved even with a reference criterion of 0.05 instead of 0.025. The benchmark cannot adjudicate order-6 forecast accuracy under the tested resource limit.

### Working probabilities and numerical cost

In independent order-6 conditions, the median pilot mean dissimilarity was 0.992, sharing frequency was 16.5% and the median information condition number was 2,812. Five-predictor scenarios had more collinearity and higher condition numbers. Sparse scenarios generally had less sharing and larger forecasts. These features coincided with poorer reference stability, so the benchmark cannot isolate their individual contributions to forecast error.

Using the already fitted exact references at orders two and three, we held the pilot combinations fixed and compared the intercept-only approximation with one using the reference fitted probabilities. At order three the median intercept-only to fitted-probability standard-deviation ratio was **1.12 for position** and **0.95 for spread**. The intercept-only value was lower for **64% of order-3 spread effects**. For order two, the corresponding ratios were 1.14 and 1.01. Across communities, the median ratio increased with the range of fitted probabilities within both orders, so stronger probability gradients did not consistently cause underestimation. The fitted-probability calculation is a sensitivity comparison, and empirical effect deviations remain the calibration criterion.

All **355 budgeted validation fits** and all **160 additional numerical-reference fits at order six** converged. The diagnostic performed **zero model fits** in all 120 conditions. An independent-cohort diagnostic took about **0.035–0.042 seconds** by order at the median. At order two, one complete-pair fit took a median of 0.018 seconds. At order three, one fit at the proposed budget, including exact fallback where applicable, took a median of 0.276 seconds. The independent benchmark took about 125 seconds with two processes. Cumulative condition runtimes were about 166 seconds for development and 194 seconds for independent validation. [Runtime summary](runtime-summary.csv).

The diagnostic was inexpensive, but the independent simulations do not establish that one random fit at the recommended budget gives reliable environmental effects. In these simulations it most often pointed to a cheaper complete enumeration at lower orders and an unresolved workload at order six.

## Reproduce

With this version of `multisite` installed, run the stages separately from the repository root. Checkpoints contain small condition results and should be kept outside Git.

```sh
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
Rscript docs/adaptive-sampling/information-budget/benchmark.R /path/to/checkpoints development
Rscript docs/adaptive-sampling/information-budget/benchmark.R /path/to/checkpoints calibrate
Rscript docs/adaptive-sampling/information-budget/benchmark.R /path/to/checkpoints independent
Rscript docs/adaptive-sampling/information-budget/benchmark.R /path/to/checkpoints report
```

For two processes, run the development or independent stage on disjoint scenario strings such as `AC` and `BD`, using the same checkpoint directory.

- [Development calibration](calibration.csv)
- [Reliability by cohort, order and budget](reliability.csv)
- [Forecasts and empirically sufficient budgets](budget-recovery.csv)
- [Working-probability sensitivity](working-probability-check.csv)
- [Reliability figure](fig-reliability.pdf)
- [Budget recovery figure](fig-budget-recovery.pdf)
- [Environmental effect errors](fig-effect-error.pdf)
- [Runtime figure](fig-runtime.pdf)
