# Validate sampling budgets on 200 simulated sites

The benchmark uses one metacommunity of 200 sites and 100 taxa. It fits linear-position abundance MS-GDUM with ridge 0.001 and holds the diagnostic settings fixed. Each order uses 20 pilot fits at 3,000 combinations and 30 site-level Bayesian bootstrap refits at 12,000 combinations. Each random verification budget uses 20 new fits.

| Order | Possible groups | Recommended groups | Draws / possible | Limiting effect | Max SD / target | Max reference RMSE / target | Precision | Coverage budget | Verification time for all budgets |
|---:|---:|---:|---:|---|---:|---:|---|---:|---:|
| 2 | 19,900 | 19,900 | 100% | Spread, env2 | 0 | 0 | Pass, exact | 1,000 | 2.7 s |
| 3 | 1,313,400 | 80,728 | 6.1465% | Position, env1 | 0.853 | 0.837 | Pass | 1,000 | 38.2 s |
| 6 | 82,408,626,300 | 72,878 | 0.000088435% | Position, env2 | 0.845 | 0.935 | Pass | 1,000 | 38.2 s |

The population percentage expresses draw count relative to possible groups. Random draws use replacement and can contain duplicates. All fit and bootstrap convergence failure counts were zero.

| Order | Pilot numerical SD for limiting effect | Site bootstrap SD | Target SD |
|---:|---:|---:|---:|
| 2 | 0.02328 | 0.03444 | 0.003444 |
| 3 | 0.008662 | 0.01670 | 0.001670 |
| 6 | 0.007858 | 0.01594 | 0.001594 |

The relative tolerance controlled these effects. The limiting pilot effect had the highest extrapolated requirement. In independent verification, the largest SD ratio came from env2 position at order 3 and env1 position at order 6. The maximum ratios of RMS bias to target at the recommended budgets were 0, 0.123 and 0.444, respectively.

Both random recommendations met the numerical precision target and agreed with their references within tolerance. Half of each recommendation failed both criteria. Orders 2 and 3 had exact references. At order 6, the independent 250,000- and 500,000-draw fits differed by at most 0.366 times the target, so the benchmark used the 500,000-draw fit. Agreement at order 6 is with that sampled reference. This single metacommunity tests the extrapolated recommendations at two orders. Further work is needed to establish reliability across datasets or the smallest passing budget.

[Recommendations](sampling-budget-recommendations.csv) · [Pilot terms](sampling-budget-terms.csv) · [Reference stability](reference-stability.csv) · [Independent verification](sampling-budget-verification.csv) · [Pilot figure](pilot-precision.pdf) · [Benchmark figure](sampling-budget-benchmark.pdf)

## Environmental coverage

The environmental diagnostic stopped at its initial 1,000 groups at every order, with fresh audits of 91.9%, 97.0% and 99.6%. At the precision budgets, all 3,000 independent audit configurations were covered at orders 3 and 6, and the complete pair population has known coverage. In this example, the coverage criterion was met with fewer groups than the budgets used to verify fitted effects.

[Coverage comparison](environmental-coverage-comparison.csv) · [Coverage figure](environmental-coverage.pdf)

## Runtime and reproduction

The run took 99 seconds end to end. Pilot fitting took 5.6 seconds, reference fitting 9.5 seconds, verification 79.1 seconds, and the two coverage calculations 1.2 seconds. Peak resident memory recorded for the parent R process was 1,592 MiB. The measurement did not capture detached worker processes. [Stage timings](runtime.csv) · [Process measurements](process-profile.csv)

With the package installed from commit `8b6ecff` or later, run from the repository root. The script keeps stage checkpoints in an ignored directory. Set `MULTISITE_PRECISION_CHECKPOINT_DIR` to choose another location.

```sh
Rscript docs/adaptive-sampling/precision-200/benchmark-sampling-budget.R
```
