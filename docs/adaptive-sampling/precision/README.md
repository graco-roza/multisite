# Numerical precision of MS-GDUM sampling

`msgdum_budget()` compares Monte Carlo variation across uniform combination fits with variation across site-level Bayesian bootstrap refits. It calculates an SD for each coefficient or an RMS SD across a fixed effect grid. The target is the larger of 10% of the site bootstrap SD and 0.001 logit units. The diagnostic estimates the required number of draws assuming inverse-square-root scaling. It keeps at least the pilot size or recommends full enumeration when that requires fewer evaluations.

The 24-site, 35-species benchmark used twelve independent 128-combination pilot fits and twenty site bootstrap draws per order. The actual bootstrap budgets were 276 pairs and 512 triplets. All pilot, reference, bootstrap and verification fits converged.

| Zeta order | Recommended / possible groups | Limiting effect | Extrapolated draws for that effect | SD at recommendation | RMSE and bias from exact fit |
|---:|---:|---|---:|---:|---:|
| 2 | 276 / 276 | Intercept | 10,591 | 0 | 0 |
| 3 | 2,024 / 2,024 | Environmental position for `env1` | 23,846 | 0 | 0 |

The relative tolerance controlled every term. At the recommended budgets, exact enumeration gives zero group-sampling SD, RMSE and bias for every effect. The benchmark evaluated the exact fit once per order and used its deterministic effects to represent the exact endpoint.

At the largest tested random budgets (256 pairs and 1,024 triplets), the maximum ratios of SD to target were 7.58 and 2.77. Maximum RMSE-to-target ratios were 7.67 and 2.96, and maximum RMS bias-to-target ratios were 2.09 and 1.22. The exercise verifies the exact-enumeration fallback on this simulated community. The accuracy of extrapolation for large combination populations remains untested. Site bootstrap SD includes residual combination sampling variation. Evaluate numerical SD and deviation from a larger reference fit separately when verifying a provisional recommendation.

[Recommendations](sampling-budget-recommendations.csv) · [Term diagnostics](sampling-budget-terms.csv) · [Independent verification](sampling-budget-benchmark.csv) · [Pilot figure](pilot-precision.pdf) · [Verification figure](sampling-budget-benchmark.pdf)

## Environmental coverage check

Each repetition stopped at its first checkpoint meeting the reference coverage and site participation targets. Coverage gains at stopping ranged from 8 to 31 percentage points.

| Zeta order | Reference coverage at stopping across paths | Final coverage budget | Fresh independent audit |
|---:|---:|---:|---:|
| 2 | 80.0–94.5% | 86 | 81.0% |
| 3 | 82.0–89.0% | 107 | 89.5% |

One order-two path stopped at 81.5% reference coverage and its independent pilot audit was 77.5%. The audit failure was recorded separately from model convergence. Environmental coverage describes representation of predictor configurations before fitting.

[Stopping checkpoints](environmental-coverage-stopping.csv) · [Final audits](environmental-coverage-audit.csv) · [Coverage figure](environmental-coverage.pdf)

The complete script took approximately 3 seconds, including PDF generation. With the package installed, run it from the repository root.

```sh
Rscript docs/adaptive-sampling/precision/benchmark-sampling-budget.R
```
