# EPA lake adaptive training and validation benchmark

The analysis uses the packaged EPA 2017 data for all 1,077 sites. Total phosphorus, total nitrogen and chlorophyll-a are log-transformed. Three added predictors enter the model alongside the nutrients and geographic spread. Lake area uses a log transform, and elevation and acid neutralising capacity use the inverse hyperbolic sine to accommodate zero or negative values. These six predictors have no missing observations in the example data.

The benchmark uses a coherent component model at orders 2, 3, 5 and 8. Each order uses five repeated random 70:30 site splits and 30 adaptive draws per training or validation budget. The minimum budget is 3,000, the target is 95% coverage at an RMS distance of 0.25, and pairwise groups are fully enumerated. For the higher orders, the local benchmark caps adaptive runs at 24,000 combinations, with 1,500 stopping reference groups per draw and 3,000 independent audit groups. A failed audit or a capped path indicates that this benchmark budget is insufficient for the coverage target.

After installing the package from this checkout, run the benchmark and render its figures.

```sh
python3 docs/adaptive-sampling/repeated-cv/run.py /path/to/epa-results --cores 6
Rscript docs/adaptive-sampling/repeated-cv/figures.R /path/to/epa-results
```

The runner records elapsed time and peak summed RSS for the R process and its workers. Summed process RSS can count shared pages more than once. The figures use the saved summaries and predictions. The prediction R objects are intermediate output and can be regenerated with the benchmark.

## Local run

The six-worker run completed in 10.1 minutes. Peak summed process-tree RSS was 2.11 GiB.

| Order | Full-data groups | Full-data audit | Training audits passed | Validation audits passed | Median total D² | Median total Pearson r | Runtime (s) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 579,426 | 100.0% | 5/5 | 5/5 | 0.153 | 0.390 | 229.0 |
| 3 | 24,000 | 73.2% | 0/5 | 0/5 | 0.158 | 0.384 | 101.9 |
| 5 | 24,000 | 96.0% | 5/5 | 5/5 | 0.104 | 0.326 | 130.7 |
| 8 | 24,000 | 99.6% | 5/5 | 5/5 | 0.033 | 0.174 | 143.7 |

Complete enumeration gave 100% coverage at order two. Order three reached the local cap and missed the coverage target in every partition. At orders five and eight, coverage and stopping stability can disagree. A passing audit indicates that the final draw represented environmental space at the specified tolerance. It provides no guarantee about model fit or prediction accuracy.

[Sampling design (PDF)](results/sampling-design.pdf) · [Accumulation diagnostics (PDF)](results/sampling-diagnostics.pdf)

Observed versus predicted [order 2](results/observed-order-2.pdf), [order 3](results/observed-order-3.pdf), [order 5](results/observed-order-5.pdf) and [order 8](results/observed-order-8.pdf).
