# EPA order-3 coverage and full-model fit

Explained deviance on the common triplets stayed between 21.61% and 21.64%. From 20% to 80% coverage, the sample grew from 282,703 to 4,666,096 triplets and deviance explained changed by −0.022 percentage points on those common triplets. All seven fits converged. [Results table](coverage-deviance.csv) and [figure](coverage-deviance.pdf).

The same full MS-GDUM was fitted at 20%, 30%, 40%, 50%, 60%, 70% and 80% sampled environmental coverage. Every fit used one nested uniform draw of triplets from the complete pool of 1,077 EPA lakes. All fits used 19 environmental predictors, environmental position and spread terms, geographic spread and the benchmark ridge strength of 0.001. The response was abundance-based dissimilarity.

Coverage was measured against one independent reference of 10,000 uniformly drawn triplets using the benchmark's RMS tolerance of 0.25. The code selected the first prefix reaching each target.

The figure and table report deviance explained on all triplets used for each fit and on the same initial training triplets used by the 20% fit. The common triplets keep the response distribution and null deviance fixed across fits. All reported scores describe in-sample fit along one seeded draw.

The largest fit constructs the same design in blocks and uses the same objective, constraints and optimizer. A 30,000-triplet check against the package fitter agreed to within 3.2 × 10⁻¹¹ in the explained-deviance fraction on both sets of rows.

Install the benchmark version of multisite at commit `e97346c`. From the repository root, run

```sh
Rscript docs/predictive-benchmark/epa-order3-coverage-deviance.R /path/to/epa-order3-coverage
```

## Parameter stability

All seven models were refitted on the same nested samples in the same basis. The new fits reproduced the original explained deviance within 0.00003 percentage points. The 80% model serves as the comparison because it uses the most triplets. It is an estimate from this sampling path.

On the shared 282,703 triplets, the 20% and 80% models differed by 0.048 percentage points RMS in predicted dissimilarity, with a maximum absolute difference of 0.30 points. The corresponding RMS differences in basis coefficients were 0.0045 for environmental position and 0.0040 for environmental and geographic spread. The largest centred effect change was for turbidity position, at 0.0052 logit units RMS. Changes can be proportionally larger for weak effects. For example, the change in nitrogen position was 0.0034 logit units RMS, compared with an effect standard deviation of 0.0047 at 80% coverage.

The predictor effect comparisons centre each predictor's contribution over the same triplets and assess environmental position and spread separately. They describe sensitivity to the number of triplets in this draw, conditional on the fitted model and lake pool. [Fit comparison](parameter-stability-summary.csv), [coefficients](coefficients.csv) and [predictor effects](predictor-effect-stability.csv).

Refit and compare the models from the repository root with

```sh
Rscript docs/predictive-benchmark/epa-order3-parameter-stability.R /path/to/epa-order3-stability
```
