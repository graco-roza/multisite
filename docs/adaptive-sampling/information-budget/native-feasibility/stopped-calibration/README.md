# Stopped feasibility calibration

The run was stopped at 11:10 Helsinki time on 15 December 2026. The active order-6 reference fit and the queued calibration and validation continuation were terminated. The last fully saved checkpoints were preserved. The independent validation cohort was never evaluated, and no calibration was frozen.

## What completed

| Order role | Planned | Checkpointed | Usable reference | Reference error | Pending or interrupted |
|---|---:|---:|---:|---:|---:|
| Order 2 | 240 | 240 | 240 | 0 | 0 |
| Order 3 | 240 | 240 | 240 | 0 | 0 |
| Maximum feasible | 240 | 17 | 7 | 10 | 223 |
| Total | 720 | 497 | 487 | 10 | 223 |

The 95% supported maximum-error criterion met its tolerance in all ten random fits in each of 105 order-3 communities. Another 135 order-3 cases used exact enumeration. At the maximum feasible order, only one community had ten random fits with a usable reference for this criterion. Six other cases used exact enumeration. Prediction precision passed in 65 of 70 random fits across seven maximum-order communities with usable references. These observed results cover only the completed, assessable cases.

## What blocked the run

- **Reference stability was harder to establish than sampling-budget feasibility.** The planner checks a model-free numerical budget against matrix dimensions and minimum storage. Verification goes further. It requires independently fitted references to agree within 0.01 across full-gradient transformations and audit predictions. All seven usable maximum-order references came from exact enumeration.
- **Curves remained unstable after very large samples.** Nine failed independent-reference sequences reached pairs of converged fits at 134,217,728 combinations per fit. Their maximum reference discrepancies still ranged from 0.022 to 0.097. In the interrupted order-6 case, the last saved pair differed by 0.072 logits on the full curves, while the largest disagreement in predicted dissimilarity was about 0.0000195. The next fit at 268,435,456 combinations was interrupted.
- **The next allocations hit the R vector heap limit.** The nine unstable reference sequences each failed when doubled to 268,435,456 combinations. A separate exact reference at 300,500,200 combinations failed with the same 16 GiB vector-memory error. The minimum-storage estimate omits temporary allocations and therefore cannot guarantee a successful fit.
- **Failed references consumed most of the higher-order runtime.** The ten failed sequences accumulated about 11.8 hours of reference fit time. The runner evaluated both members of each independent pair before checking for errors, so it attempted a second allocation at the same size even after the first failed. An early exit on an allocation failure would save that duplicate work. It would leave the reference unresolved.

## Archive

- [Verification status for all 720 conditions](verification-status.csv.gz) distinguishes exact, random, unresolved and pending conditions.
- [Reference status and error messages](reference-failures-and-status.csv) and [reference histories](reference-history.csv) record completed reference sequences.
- [Recovery by order role](reliability-by-order-role.csv) separates exact enumeration from random-sampling evidence. [Recommended-budget scores](recommended-budget-scores.csv.gz) retain the per-fit results.
- The [checkpoint archive](calibration-checkpoints.tar.gz) contains all saved profiles, fit states, condition results and worker logs, including intermediate reference fits from the interrupted case. It contains neither drawn combination matrices nor empirical datasets. The CSV and figure exports can be regenerated with the existing independent-validation report from the extracted checkpoints.
