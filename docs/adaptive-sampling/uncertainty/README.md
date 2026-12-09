# Combination-sampling uncertainty in the EPA lakes

`msgdum_sampling()` uses 30 repeated uniform sampling paths by default.
Each path adds groups without replacement. The audit groups are drawn
once per order independently of every sampling path and stopping
reference. An empirical interval therefore describes variation across
combination samples evaluated against the same audit. The Monte Carlo
standard error in `curves.csv` describes precision of the mean of the
repetitions. Wilson bounds in `history.csv` describe finite-audit
uncertainty for an individual sample.

All repetitions are measured on common budgets. Custom reporting
budgets leave the original stopping checkpoints intact. A median or
interval for the selected budget includes outcomes capped by the
maximum. `selected-budgets.csv` reports the cap and audit-failure
rates separately.

## Reproduce the benchmark

With the development branch installed, run from the repository root.
This experiment uses the full set of 1,077 EPA lakes, log-transforms
the included environmental predictors, and uses orders 2, 3, 5 and 8.
It uses the package defaults for the growth grid, coverage target,
tolerance and reference size. It uses six worker processes and retains
the independent primary sample and fresh fitting sample in memory
during the diagnostics.

```sh
python3 docs/adaptive-sampling/uncertainty/run.py /path/to/epa-uncertainty --cores 6
Rscript docs/adaptive-sampling/uncertainty/plot-uncertainty.R /path/to/epa-uncertainty
```

The runner uses POSIX `ps` to sample resident memory for the main
process and its workers every 0.5 seconds. Summed resident memory can
include shared pages more than once. `runtime.csv` reports sampler
time and `resources.csv` includes process startup and output time.

Use `repeats = 1L` to run only the primary pilot and fresh draw.
The high-level model fitting and cross-validation functions use that
single-pilot workflow. For repeated diagnostics on a memory-limited
machine, set `cores = 1L`.
