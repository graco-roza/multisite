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
