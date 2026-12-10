# EPA lake adaptive training and validation benchmark

The analysis uses the packaged EPA 2017 data for all 1,077 sites. Total phosphorus, total nitrogen and chlorophyll-a are log-transformed. Three added predictors enter the model alongside the nutrients and geographic spread. Lake area uses a log transform, and elevation and acid neutralising capacity use the inverse hyperbolic sine to accommodate zero or negative values. These six predictors have no missing observations in the example data.

The benchmark uses a coherent component model at orders 2, 3, 5 and 8. Each order uses five repeated random 70:30 site splits and 30 adaptive draws per training or validation budget. The minimum budget is 3,000, the target is 95% coverage at an RMS distance of 0.25, and pairwise groups are fully enumerated. For the higher orders, the local benchmark caps adaptive runs at 24,000 combinations, with 1,500 stopping reference groups per draw and 3,000 independent audit groups. A failed audit or a capped path indicates that this benchmark budget is insufficient for the coverage target.

Install the package from this checkout, then run:

```sh
python3 docs/adaptive-sampling/repeated-cv/run.py /path/to/epa-results --cores 6
Rscript docs/adaptive-sampling/repeated-cv/figures.R /path/to/epa-results
```

The runner records elapsed time and peak summed RSS for the R process and its workers. Summed process RSS can count shared pages more than once. The figures use the saved summaries and predictions. The prediction R objects are intermediate output and can be regenerated with the benchmark.
