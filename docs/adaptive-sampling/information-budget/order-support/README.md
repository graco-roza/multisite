# Sampling budgets within order-specific environmental support

`msgdum_information()` now compares the original full-gradient criterion with an order-specific supported-gradient criterion and a response-scale prediction criterion. The default continues to use the pointwise full-gradient forecast. The diagnostics estimate the same sandwich covariance from two uniform pilot samples and fit zero regression models. The benchmark uses the joint Gaussian probability approximation at the same safety multiplier of 2 for every target.

A third independent uniform pilot estimates marginal support. Position is the mean of the site predictor values in each group. Raw environmental spread is the mean pairwise difference in those values. The regression applies the I-spline to site predictor values before taking pairwise differences. Inserting a raw difference into that spline would change the estimand. The diagnostic instead bins the actual aggregated I-spline columns by raw spread and interpolates their conditional averages, anchored at the lower interval bound. The original transformations and coefficients remain intact. Those conditional summaries can vary with the distribution of position across spread bins. Geographic spread uses the existing I-spline of mean pairwise geographic distance directly.

The maximum criterion applies to the evaluated grids or joint configurations. The distribution-weighted criterion uses the maximum term-level RMS with equal-mass quantile grids. Response-scale prediction uses complete rows of the existing model design on uniform combinations. It linearises the inverse logit at a single working probability; it may differ from the actual response change when fitted probabilities vary considerably or lie close to 0 or 1. Marginal environmental intervals do not establish joint environmental support.

## Development snapshot

The [archived snapshot](development-snapshot/) contains all 32 development pilots and 17 fitted conditions. The fits include all eight pairwise cases, seven triplet cases, and one condition each at orders 5 and 8. The distribution and interval figures illustrate E1. The interval tables contain every predictor.

Median forecasts across the eight simulated communities per order are shown before substituting exact enumeration. An order-specific criterion reduced the budget at every order in this snapshot. Both the supported maximum and the supported RMS budgets still increased with order.

| Order | Full-gradient maximum | 95% supported maximum | 95% supported RMS | Prediction maximum |
|---:|---:|---:|---:|---:|
| 2 | 362,992 | 89,613 | 28,593 | 9,471 |
| 3 | 980,654 | 165,600 | 52,529 | 4,096 |
| 5 | 5,221,226 | 504,896 | 152,174 | 4,096 |
| 8 | 34,443,220 | 2,135,641 | 634,511 | 4,096 |

For the first completed order-8 case, two independent reference fits of 4,194,304 draws each agreed within 0.0056 logits on the full gradient. The reference sequence used about 89 seconds of fit time. All five nested verification fits met their respective 0.05 tolerance at each of the following recommended budgets.

| Precision target | Draws | Worst target error across five fits | Mean maximum full-gradient error (logits) |
|---|---:|---:|---:|
| Full maximum | 2,671,084 | 0.0301 logits | 0.0211 |
| Supported maximum at 95% | 200,888 | 0.0343 logits | 0.0737 |
| Supported RMS at 95% | 58,538 | 0.0268 logits | 0.1231 |
| Prediction maximum | 4,096 | 0.00843 dissimilarity | 0.4112 |

In that case, 8,080 of 8,192 audited configurations had reference predictions at or above 0.95. At 4,096 draws, the working derivative's median RMS discrepancy from the actual response change across those configurations was 0.00023 dissimilarity. A derivative using the fitted reference probability reduced that discrepancy to 0.000016. In the archived pairwise saturation cases, the pooled median working-derivative discrepancy was about 0.010. The dependence on working probability warrants checking actual predictions even when the response-scale forecast is small.

Median diagnostic times were 0.113 s for the full maximum, 0.108 s for the 95% supported maximum, 0.123 s for the 95% supported RMS, and 0.675 s for the prediction maximum. These include pilot generation and covariance estimation. Calibration and independent validation remain pending. The empirical runs depend on simulation calibration and are outside this snapshot.

## Benchmark protocol

The simulation benchmark reuses the established generator and independent cohort seeds from the simultaneous-forecast campaign. It uses two communities per cell in four selected cells of the earlier fractional design. Each cohort has 32 community–order conditions spanning site counts of 80, 140, 180 and 300, and orders 2, 3, 5 and 8. This is a staged comparison of precision targets, with a smaller set of simulation cells and repetitions per cell than the earlier full-gradient calibration.

Each condition tests 90%, 95% and 99% marginal support with maximum and RMS error. All forecasts use the same uniform combination seeds across targets. Verification fits use five independent uniform streams, with each budget taking a prefix of each stream. They use zero ridge and the existing constraints on position and spread. Exact fits are counted separately from random fits. Higher-order reference samples double until two independently sampled fits agree within 0.01 across the full transformation grids and the independent response prediction rows. This is an operational stability criterion. The code reports physical representation failures and does not impose a numerical budget cap.

The independent audit draws measure realised marginal support and evaluate predictions at 8,192 combinations. The report retains full-gradient error even when a recommendation targets supported gradients or predictions. Tail errors on raw spread use a separate conditional basis summary anchored at the same lower supported boundary. These tail errors describe environmental contribution error against the reference, with a different scale and interpretation from full site-gradient errors. The response audit compares the actual inverse-link prediction change with the working derivative approximation, and with an audit-only derivative evaluated at the reference model's predicted probability. Predictions at or outside 0.05 and 0.95 are reported separately.

## Reproduce

From the repository root, install the current package in the R library you will use and choose an external checkpoint directory. The campaign runs one fit at a time. Work is checkpointed by community, order, budget and repetition.

```sh
ROOT=docs/adaptive-sampling/information-budget/order-support
STORE=/path/to/checkpoints
sh "$ROOT/campaign.sh" "$STORE" development /path/to/development-results
Rscript "$ROOT/calibrate.R" "$STORE"
sh "$ROOT/campaign.sh" "$STORE" validation /path/to/validation-results
```

The calibration script selects the supported criterion with the lowest average recommended budget among those meeting 90% random-fit recovery after complete development accounting. The independent cohort tests the frozen criterion without retuning. Once simulation calibration is established, the empirical runner compares it against the full and prediction targets on EPA, southwest and AusPlots. The underlying data and large fit checkpoints are not stored in Git.

```sh
Rscript "$ROOT/prepare-empirical.R" "$STORE" /path/to/ausplots-csv-files
sh "$ROOT/campaign.sh" "$STORE" empirical /path/to/empirical-results
```
