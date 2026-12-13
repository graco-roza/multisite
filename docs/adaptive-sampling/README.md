# Adaptive environmental coverage sampling

See the [streaming sampler benchmarks](performance/README.md) for numerical equivalence, runtime and peak memory. The [numerical precision benchmark](precision/README.md) uses independent model fits to assess a combination budget.

`msgdum_sampling()` estimates a combination budget from the first order-specific sample that reaches the coverage, site representation and stability criteria. Training-site centring and scaling are shared across orders. The reference draw drives stopping. A separate audit tests the final budget. The main diagnostic also reports rank, condition number and audit coverage in the regression basis.

`sampling = "auto"` uses the selected budget and fits the model on an independent uniform sample of that size. The fit stores both the stopped-pilot and fresh-sample audit results. In cross-validation both draws use the training sites of the fold. The validation sampler and its seed are independent. The fixed-size default remains `sampling = "random"`. A model fitted at the budget cap can still be useful, and its diagnostics show whether the sampler reached its goals.

The uniform sampler permutes combination ranks when ranks are exactly representable. It uses integer-vector hashing for larger populations. Complete enumeration uses direct generation. Space-filling draws prioritise candidate matches to poorly covered configurations and use novelty to fill the rest of each growth batch. They are coverage benchmarks. The independent uniform draw is available for fitting. A targeted sample is supplied unit weights only when it enumerates the population.

## EPA benchmark

Run from the repository root with the package installed from the current checkout. The sampler uses the bundled EPA macroinvertebrate lake data and log-transformed phosphorus, nitrogen and chlorophyll-a. The benchmark uses environmental predictors and leaves the geographic design term disabled.

```sh
python3 docs/adaptive-sampling/run.py /path/to/epa-results --workers 4
Rscript docs/adaptive-sampling/summarise.R /path/to/epa-results /path/to/epa-summary
```

The runner uses POSIX `wait4()` to record elapsed time and process peak resident memory for each job. It writes job logs, resumes successful jobs and stops after any failed worker. `--plan-only` and `--fit-only` separate selection from the model comparisons. `--smoke` runs one split and its 3,000-group fits. Use separate output directories for different benchmark settings.

- Five seeded 70:30 site splits are shared by all orders and budgets. Each order and split uses a common fixed validation sample of up to 10,000 groups. All compared fits use the same training-site spline bases, predictor transformations and ridge penalty. Abundance total and coherent component responses follow their existing estimators.
- Fixed budgets are 3,000, 10,000, 30,000, 100,000 and 300,000 groups. Budgets above the population size enumerate the population. The adaptive benchmark caps sampling at 300,000 by default to match the largest fixed budget. Increase this with `MULTISITE_BENCHMARK_MAX`. The package sampler defaults to a maximum of 1,000,000.
- The calibration grid assesses tolerances 0.10, 0.25 and 0.50 and targets 90%, 95% and 99% along a shared uniform growth path. Distinct selected sizes each get a fresh uniform fitting sample. The main benchmark compares the default stopped and fresh samples, a fresh sample with the preceding order's selected count as its minimum, and space-filling coverage. Space-filling receives no model fit.
- Raw coverage comparisons use a common audit of 100,000 groups per split and order. The transformed audit uses a fixed 2,000-group subset of this audit to keep nearest-neighbour searches tractable. Site coverage measures the observed site pool. It is not a power calculation.
- Predictor importance is the reduction in validation explained deviance under five site-level permutations of one predictor at a time. Every comparison uses the same permutations, which keeps the evaluation paired. Coefficient stability and spline-contribution stability are RMS differences relative to the 300,000-group fit (or the full population if smaller) in that split and order. Spline contributions are evaluated on a common 500-row subset of the validation design. The coherent model's total and heterogeneity-share coefficients are on their respective link scales.

The initial [performance pilot](performance-pilot.csv) used one 754-site training split on Apple Silicon. The process took 33.15 seconds and peaked at 1,278,377,984 bytes of resident memory. These timings guided the worker limit for the full benchmark. The pilot used native component predictor attribution to measure its cost. The full benchmark uses the paired validation permutation diagnostic described above.

[Repeated sampling uncertainty](uncertainty/README.md) provides the
30-repetition diagnostic and EPA benchmark. Use `repeats = 1L` to
reproduce the single-pilot selections in the five-split comparison.
