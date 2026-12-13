# Joint response and environmental sampling

This model-free benchmark uses one simulated metacommunity with 200 sites and 100 species. A second scenario thins the same community matrix while keeping every site occupied and preserving the environmental gradients. Both scenarios use orders 2, 3 and 6, the same three sampling strategies, an 80% target for each geometric coverage metric and a maximum CDF discrepancy of 0.10. Each strategy has 30 independent repetitions and shares a uniform 3,000-draw reference and an independent 3,000-draw audit within each order. No regression models are fitted.

## Combination budgets

All 30 repetitions passed the pilot criteria for every scenario, order and strategy. An independent draw at each recommended budget also passed all criteria. Bold entries mark the fewest draws within each row, including ties. Budgets count draws, which may repeat combinations. The tables and budget figures give the empirical intervals and independent audit results.

| Scenario | Order | Uniform | Species-informed | Environmental |
| --- | ---: | ---: | ---: | ---: |
| Regular | 2 | 1,200 | 1,567 | **1,100** |
| Regular | 3 | **2,000** | **2,000** | **2,000** |
| Regular | 6 | 3,934 | 3,934 | **3,600** |
| Sparse | 2 | **3,934** | 4,000 | **3,934** |
| Sparse | 3 | **2,000** | **2,000** | **2,000** |
| Sparse | 6 | 2,267 | 3,334 | **2,200** |

## What shapes the budgets

- **Environmental coverage can understate the budget.** Using the same uniform pilot paths and requiring only 80% environmental coverage plus full site participation, the rounded-up mean first passing budget was 2,267 draws for regular order six and 1,200 draws for sparse order two. The corresponding joint diagnostic required 3,934 draws in both cases. In sparse order two, the first uniform checkpoint averaged 80.8% environmental coverage and 62.5% joint coverage. These environmental-only comparisons use the existing pilot histories, without a separate audit at those smaller budgets.
- **Species-informed sampling placed more draws in the rare sharing part of the response distribution.** The regular uniform references shared at least one species in every draw. In the sparse scenario, the corresponding percentages at orders two, three and six were 88.63%, 31.83% and 0.33%. The order-six reference and audit each contained ten sharing events out of 3,000 draws. Dissimilarity varied in every reference. At 1,000 draws in sparse order six, species-informed sampling raised the unweighted sharing fraction from 0.24% to 50.30% and response coverage from 99.68% to 100%. The weighted sharing fraction was 0.22%, and effective sample size was about half the number of draws. Joint coverage at the same budget averaged 80.77% for species-informed sampling and 89.20% for uniform sampling. Species-informed sampling required more draws than either alternative to pass the combined criteria at that order.
- **Environmental stratification improved geometric coverage slightly.** At 1,000 draws, mean environmental coverage increased from 80.83% to 80.95%, 71.80% to 71.96%, and 67.49% to 67.98% at orders two, three and six respectively, compared with uniform sampling. The environmental sampler retained the lowest verified budget or tied for it in each comparison. Its unit weights are uncorrected. Passing the empirical CDF checks in these simulations does not establish that the sampling distribution is unbiased. The largest reference–audit projected CDF distance was 0.0423.
- **Draw efficiency and elapsed time can differ.** At sparse order six, the environmental sampler required 2,200 draws and took 3.19 seconds, compared with 2,267 draws and 2.91 seconds for uniform sampling. The regular and sparse diagnostic runs took 25.7 and 29.0 seconds respectively. The full script took about 57 seconds with two workers. Parent peak resident memory was about 331 MiB. A live snapshot including both workers was about 0.76 GiB. The simultaneous peak across all processes was not measured.

The reference describes combinations of the observed sites. The finite set of projections can reveal distributional differences without guaranteeing multivariate agreement. These scenarios share one set of environmental gradients, so differences in budget and runtime should be interpreted in that context. Effective sample size describes weight concentration among combination draws.

## Reproduce and inspect

With this version of `multisite` installed, run the script from the repository root.

```sh
Rscript docs/adaptive-sampling/joint-representation/benchmark-joint-sampling.R
```

- Regular scenario — [coverage](regular-coverage.pdf), [budgets](regular-budget.pdf), [summary](regular-summary.csv), [history](regular-history.csv), [repetitions](regular-repetitions.csv), [audit](regular-audit.csv), [reference](regular-reference.csv).
- Sparse scenario — [coverage](sparse-coverage.pdf), [budgets](sparse-budget.pdf), [summary](sparse-summary.csv), [history](sparse-history.csv), [repetitions](sparse-repetitions.csv), [audit](sparse-audit.csv), [reference](sparse-reference.csv).
- [Regular common checkpoints](regular-common-checkpoints.csv), [sparse common checkpoints](sparse-common-checkpoints.csv), [regular runtime](regular-runtime.csv), [sparse runtime](sparse-runtime.csv).
