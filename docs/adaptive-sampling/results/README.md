# EPA lake benchmark results

The benchmark used all 1,077 EPA lakes in five repeated 70:30 site splits,
with 754 training lakes and 323 validation lakes per split. It completed
181 distinct fitting jobs, each with a total and a coherent component
model. Exact-enumeration fits were reused when multiple budgets defined
the same population. No model fit reported an optimisation failure.

## Budgets and coverage

The table shows medians across the five splits for the default adaptive
uniform strategy, using tolerance 0.25 and target coverage 95%. The
validation column refers to the total model's explained deviance.

| Zeta order | Training combinations | Common-audit coverage of fresh sample | Validation explained deviance |
| --- | ---: | ---: | ---: |
| 2 | 283,881 (all pairs) | 100.000% | 0.0811 |
| 3 | 96,000 | 99.855% | 0.0895 |
| 5 | 12,000 | 99.824% | 0.0651 |
| 8 | 12,000 | 99.978% | 0.0237 |

At order five, selected budgets ranged from 12,000 to 24,000. The
space-filling benchmark selected 48,000 at order three and 12,000 at
orders five and eight. The nondecreasing minimum started from complete
pairwise enumeration and reached the 300,000-group benchmark cap at
every higher order. That constrained path had too few budget increases
to meet the default two-step stability criterion.

At tolerance 0.10, every non-pairwise calibration path reached the cap
before meeting the stopping rule. At the 95% target, median audit
coverage at that tolerance was 93.60% at order three, 97.51% at order
five and 99.35% at order eight. The stopping rule also requires stable
coverage gains and the specified level of site representation.

[Combination coverage](epa-combination-coverage.png) and
[calibration budgets](epa-calibration.png) show the observed
contraction in the number of groups needed at higher orders for
this benchmark. The site-level diagnostic first crossed 95% median
coverage at 552 of the tested site counts. This describes representation
of the observed lakes at tolerance 0.25.
[Site coverage curve](epa-site-coverage.png)

## Validation and numerical stability

Across orders three, five and eight, the median paired difference in
total validation explained deviance between the fresh adaptive sample
and the 300,000-group fit was between 0.00002 and 0.00082. The larger
nondecreasing budgets produced small gains and losses across orders.
The table reports coverage for this dataset and these five splits.
It leaves statistical power and the generalisation of the tolerance to
other data open.

The adaptive fresh-sample designs had numerical rank 19 out of 19
throughout this benchmark. Median condition numbers increased from
148 at order two to 487 at order eight. High environmental coverage
and full numerical rank can coexist with poor conditioning.

The fit workers record elapsed time and peak resident memory, including
the two architectures, diagnostics and the paired permutation exercise.
The maximum observed peak was 1.04 GB. The separate selection histories
contain sampler runtimes. Three workers were retried after a benchmark
script was edited during execution. All three completed successfully
on retry.

[Validation figure](epa-validation.png) ·
[Model scores and diagnostics](epa-model-scores.csv) ·
[Optimisation and undefined-score flags](epa-model-issues.csv) ·
[Predictor importance](epa-validation-importance.csv) ·
[Coefficients](epa-coefficients.csv) ·
[Coefficient stability](epa-coefficient-stability.csv) ·
[Spline contribution stability](epa-spline-stability.csv) ·
[Resource use](epa-resources.csv)

[Selection comparisons](epa-selection.csv) ·
[Stopping histories](epa-history.csv) ·
[Tolerance and target calibration](epa-calibration.csv) ·
[Site coverage data](epa-site-coverage.csv)
