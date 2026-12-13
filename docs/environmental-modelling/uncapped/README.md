# EPA lake models with uncapped sampling

The analysis retained 1,055 lakes with all eight transformed environmental predictors. The information diagnostic supported illustrative orders 2, 3 and 6. The coverage search used an 80% target and five repetitions. The table gives audited coverage of the diagnostic's fresh samples. Coverage is known exactly where every combination was enumerated.

| Order | Groups | Fresh coverage | Stopping result | Bootstrap refits converged |
| --- | --- | --- | --- | --- |
| 2 | 555,985 | 100.0% | complete enumeration | 99/99 |
| 3 | 32,768,000 | 100.0% | mean budget | 99/99 |
| 6 | 614,400 | 99.8% | mean budget | 99/99 |

The full-data fits drew uniform groups at the selected budgets. The Bayesian bootstrap used the same site weights across orders and drew the full fitted budget for each of the 99 refits per order. The three repeated 70:30 validation splits shared site partitions across orders. Training and validation budgets were estimated separately from their predictors and coordinates. See the [split budgets and audits](validation-budgets.csv) and [validation scores](validation-scores.csv).

| Order | In-sample D² | In-sample RMSE | Median validation D² | Median validation RMSE |
| --- | --- | --- | --- | --- |
| 2 | 0.1656 | 0.1055 | 0.1501 | 0.1045 |
| 3 | 0.1714 | 0.05217 | 0.1559 | 0.05167 |
| 6 | 0.08094 | 0.01278 | 0.07521 | 0.01242 |

The same 12,000-combination groups were used to compare predictions from the fixed-budget and uncapped fits. Position differences use fitted logit coefficients. Spread differences use the fitted spline transformations on the same predictor grids. The [stability data](budget-stability.csv) also report all-coefficient RMS and maximum absolute prediction differences.

| Order | RMS difference in predictions | Position coefficient RMS difference | Spread transformation RMS difference |
| --- | --- | --- | --- |
| 2 | 0.003523 | 0.01388 | 0.03031 |
| 3 | 0.001365 | 0.01712 | 0.03195 |
| 6 | 0.0002106 | 0.01367 | 0.01183 |

| Stage | Elapsed minutes |
| --- | --- |
| Full-pool coverage | 46.27 |
| Three full-data fits | 3.79 |
| Three splits at each order | 50.43 |
| 99 bootstrap refits per order | 198.19 |
| Quarto render from computed checkpoints | 1.28 |

The GDUM ribbons are pointwise lake-level Bayesian bootstrap intervals. The [position intervals](position-intervals.csv) and [spread endpoints](spread-endpoints.csv) describe model terms conditional on the fitted basis and the observed lakes.

## Figures

- [Environmental coverage](fig-environmental-coverage-1.png)
- [Environmental responses](fig-environmental-responses-1.png)
- [Observed predicted](fig-observed-predicted-1.png)
- [Order information](fig-order-information-1.png)
- [Sampling algorithms](fig-sampling-algorithms-1.png)
- [Species sharing](fig-species-sharing-1.png)
