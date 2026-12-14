# Simultaneous MS-GDUM information budgets

This experiment compares the default pointwise forecast, a Bonferroni forecast and a joint Gaussian forecast at seven safety multipliers (0.5, 0.75, 1, 1.5, 2, 3 and 4). The diagnostic uses two uniform pilot samples and an intercept-only working probability. It reuses the fitted model's environmental basis and the sandwich covariance of group scores. The Gaussian approximation draws Gaussian coefficient errors and calibrates the maximum absolute error over the environmental contrasts. This accounts for correlations between contrasts in the working approximation. It still uses a working probability and can miss the consequences of changing probabilities along a gradient, active coefficient constraints and finite-sample bias. No regressions are fitted in the diagnostic.

## Development snapshot

The development pilots covered all 960 community–order conditions. Median forecasts at safety 1, before switching to exact enumeration, were as follows.

| Order | Pointwise | Bonferroni | Joint Gaussian |
|---:|---:|---:|---:|
| 2 | 432,270 | 1,595,400 | 571,301 |
| 3 | 1,362,951 | 5,123,032 | 1,771,957 |
| 5 | 8,898,705 | 32,982,537 | 11,492,067 |
| 8 | 78,165,943 | 312,472,963 | 102,873,542 |

The [development snapshot](development-snapshot/) contains partial results. Among 21 community–order conditions where both the pointwise and joint Gaussian forecasts at safety 0.5 used random sampling, the corresponding recovery rates were 85.7% and 89.5%. Each condition used five matched sampling repetitions. The snapshot covers 300 of the 960 conditions, including all 240 pairwise cases. The comparison covers pairs and triplets, with no evidence yet here about higher-order reliability. The nominal 95% working probability does not assure 95% numerical recovery.

In the 48 paired timing cases, median complete diagnostic times were 0.048 s for pointwise, 0.049 s for Bonferroni and 0.126 s for joint Gaussian. These measurements include both pilots. The process-level RSS estimates use periodic sampling, so brief transient allocations could be missed. The largest observed process RSS in this snapshot was 193 MiB.

At order 2, 5,018 of the 5,040 method–multiplier recommendations switch to exact enumeration. Also, 36 forecasts at order 5 and 2,205 at order 8 exceeded the existing native group-matrix representation after accounting for exact enumeration. These are unresolved resource cases. The campaign has no application-level budget cap. A full calibration, independent simulation validation, and EPA, southwest and AusPlots evaluations are pending. A preliminary multiplier should not be treated as calibrated.

## Protocol

- Each cohort has 12 cells covering all four site counts and three predictor counts. The ecological factors are assigned using a balanced half-fraction across those cells. Pairings of correlation, density and filtering regimes are balanced. This is a fractional design and cannot identify every ecological interaction. Five- and ten-predictor simulations include predictors omitted from the species niche model. Correlation can make those predictors indirectly associated with composition.
- Each cell in each cohort has 20 independently simulated 60-taxon communities and orders 2, 3, 5 and 8. Separate seed ranges identify development and validation. Five independent uniform paths per community–order use identical nested prefixes across forecasts. An exact population is fitted once and reported separately. Fitting is linear in position, with monotone I-spline spread and zero ridge.
- Pair and triplet references enumerate whenever feasible. For higher orders, the program compares two independent reference fits at each budget and doubles the budget until the maximum grid error is at most 0.01 logit units. The reported reference averages the two stable effects. Enumeration is also used where feasible and cheaper than the two next reference fits, or where the recommendations call for it. Agreement between two large fits is an operational stability check. It cannot certify exact agreement with the combination population.
- Every test fit is scored on a common independent draw of combinations from the same sites. Explained deviance and RMSE assess agreement on those combinations. They do not measure prediction at unseen sites. Environmental recovery uses a maximum absolute error of 0.05 logits over each anchored transformation. The first passing tested budget is a grid-based observation, not an estimate of the exact threshold. Separate position, spread and convergence results are retained. The intervals in the reliability plot resample independent communities within scenario, keeping related orders and repetitions together.
- Fits and reports are resumable. The external runner records sampled process RSS and nonzero exit codes. A memory or representation failure is unresolved. The report freezes a configuration only after full development accounting and at least 90% random-fit recovery with no unresolved conditions for that configuration. It chooses the smallest median random budget among eligible configurations. If no configuration qualifies, development has not established a calibration for the full design.

## Reproduce

From the repository root, install the current package in the R library used for the runs. Use an external checkpoint directory. RDS checkpoints contain model coefficients and reference effects, while empirical working datasets stay outside Git.

```sh
ROOT=docs/adaptive-sampling/information-budget/simultaneous
STORE=/path/to/checkpoints
Rscript "$ROOT/plan.R" "$STORE" development
python3 "$ROOT/run.py" "$STORE" development --workers 2
Rscript "$ROOT/report.R" "$STORE" development /path/to/development-results
Rscript "$ROOT/cost.R" /path/to/development-results
```

If development writes `frozen.rds`, run the independent cohort with the same commands and the cohort name `validation`. Then use the frozen method for the empirical analysis.

```sh
Rscript "$ROOT/empirical.R" "$STORE" /path/to/ausplots-csv-files
python3 "$ROOT/run.py" "$STORE" empirical --workers 2
Rscript "$ROOT/report.R" "$STORE" empirical /path/to/empirical-results
```

The empirical script uses the package's EPA data with eight established predictors, incidence records from `gdm::southwest`, and the two AusPlots percent-cover and environmental CSV files. Longitude and latitude enter the comparison as geographic spread. The empirical budgets span one-half to four times the frozen recommendation.
