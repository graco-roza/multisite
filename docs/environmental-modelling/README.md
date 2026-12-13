# EPA MS-GDUM modelling example

The tutorial fits all eight environmental predictors at orders 2, 3 and 6 on 1,055 of the 1,077 EPA lakes. All analyses use the same lakes with complete environmental records. The transformed predictor distributions are available in [predictor-distributions.csv](predictor-distributions.csv). On the retained lakes, the absolute sample skewness is below 0.90 for all eight model inputs. Total phosphorus and nitrogen remain correlated (`r = 0.79`), as do pH and conductivity (`r = 0.77`).

## Reproduce the uncapped tutorial

[Results and figures from the uncapped analysis](uncapped/README.md).

The tutorial uses an 80% target for the full pool and for each training and validation pool. Full-data models and their 99 site-level bootstrap refits use the budgets selected by the full-pool search. The validation pools choose their own budgets from their environmental predictors and coordinates.

Run the analysis from the repository root with this version of the package installed. The output folder stores stage checkpoints and CSVs with coverage audits, cross-validation results, comparisons with the 12,000-combination fits, bootstrap convergence and elapsed times.

```sh
Rscript docs/environmental-modelling/run-uncapped.R /path/to/output
```

Set `MULTISITE_EPA_CHECKPOINT_DIR` to that folder when rendering the vignette to reuse completed computations.

## Fixed-budget baseline

In the previous tutorial, the 32,000-group coverage pilots stopped at the cap at all three orders. Fresh-sample audits were 29.2%, 47.9% and 96.4%, respectively. The full-data models below use 12,000 combinations per order. Cross-validation uses 3,000 combinations on each side of each of three random 70:30 site splits.

### Matched model comparison

The original model uses log-transformed phosphorus, nitrogen and chlorophyll-a. The expanded model uses eight variables, including phosphorus and nitrogen, so the two models use different predictor sets. Both models use linear position, geographic spread and the same ridge strength. They share the lakes and the exact combinations within every fit and validation comparison. D² uses the training-mean baseline within each split. The comparison describes these three splits. Neither predictor selection nor order selection used their scores.

| Order | Predictors | In-sample D² | In-sample RMSE | Median held-out D² | Median held-out RMSE |
|---:|---:|---:|---:|---:|---:|
| 2 | 3 | 0.0970 | 0.10949 | 0.1022 | 0.10584 |
| 2 | 8 | 0.1577 | 0.10591 | 0.1603 | 0.10231 |
| 3 | 3 | 0.1064 | 0.05338 | 0.1045 | 0.05314 |
| 3 | 8 | 0.1710 | 0.05164 | 0.1597 | 0.05169 |
| 6 | 3 | 0.0484 | 0.01283 | 0.0545 | 0.01175 |
| 6 | 8 | 0.0812 | 0.01266 | 0.0936 | 0.01154 |

[Full precision](predictor-comparison.csv) and [split-level scores](predictor-comparison-splits.csv) are available. With the package installed, reproduce these tables from the repository root with

```sh
Rscript docs/environmental-modelling/compare-predictors.R /path/to/output
```

### Bayesian bootstrap and effect plots

All 99 refits converged at each order. The forest and spread panels use matched order colours and show central 90% lake-level Bayesian bootstrap intervals. The spread ribbons give pointwise intervals. Nitrogen and pH position intervals span zero at all three orders, and the agriculture spread curve is weak at order 2. All eight predictors were retained. [Position estimates and intervals](position-intervals.csv), [spread endpoint estimates and intervals](spread-endpoints.csv), [GDUM figure](gdum-effects.png), [validation figure](linear-position-validation.png).
