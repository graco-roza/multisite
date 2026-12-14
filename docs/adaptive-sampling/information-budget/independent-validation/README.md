# Independent validation of environmental sampling budgets

This experiment asks whether independently sampled combinations produce consistent environmental curves at a budget recommended by `msgdum_information()`. The package and regression architecture are unchanged. The diagnostic uses the joint Gaussian approximation and fits zero regressions. All numerical verification fits use the existing additive MS-GDUM objective with linear position, monotone spread splines and zero ridge.

## Feasibility-based continuation

The calibration snapshot below is the original analytical campaign and remains a historical reference. The resumed campaign uses the planning result from `zeta_order_information()` to select order two, order three and the maximum feasible order. It retains the analytical maximum previously archived, the new compositional maximum, and the maximum feasible order. The planning table exports per-order eligibility and exclusion reasons. The study retains the original response, verification targets and ten nested sampling repetitions.

For a resumed run, set `MULTISITE_ANALYTICAL_CACHE` to the earlier checkpoint directory, use a fresh checkpoint directory for the new plan, and retain the same simulated communities. Previous analytical profiles and matching reference or verification fits are eligible for reuse. The planning pilot has its own deterministic seed. The test at the supported 95% maximum-error setting uses the recommendation in the plan directly. The feasibility screen accepts a per-fit budget via `MULTISITE_FEASIBILITY_MEMORY_GIB` and uses physical RAM on macOS and Linux when this is unset. This is a minimum-storage test. A feasible planning result can still exceed available resources during a fit.

## Calibration snapshot

Both 240-community cohorts were generated. The [calibration snapshot](calibration-snapshot/) covers 88 profiled communities and 29 completed community–order fit conditions across the calibration cohort. Maximum informative orders in those profiles ranged from 5 to 39. The independent cohort has not been evaluated. These partial results cannot establish 90% reliability.

| Order role and target | Random communities assessed | Random fits meeting the target | Exact alternatives |
|---|---:|---:|---:|
| Order 2, 95% supported RMS | 4 | 39/40 | 10 |
| Order 3, 95% supported maximum | 5 | 50/50 | 9 |
| Order 3, 95% supported RMS | 9 | 90/90 | 5 |
| Maximum informative order, prediction | 1 | 8/10 | 0 |
| Maximum informative order, 95% supported maximum | 0 | — | 1 |
| Maximum informative order, 95% supported RMS | 0 | — | 1 |

In the illustrated order-3 community (S02 replicate 1), all ten curves met the 95% supported-maximum tolerance at 349,545 draws. Seven of the ten met the full-gradient tolerance at that budget. The maximum supported error in this set of fits was 0.0253 logits, while the largest full-gradient error was 0.0673 logits. At 105,569 draws the supported RMS criterion passed in all ten fits, with a largest RMS of 0.0309 logits. The chart overlays the actual ten independently sampled fits on their exact-enumeration reference.

In the first completed maximum-order case (S09 replicate 1, order 5), the exact population contained 24,040,016 combinations. Both supported-gradient rules selected enumeration. Eight of the ten models fitted at the prediction recommendation of 4,096 combinations met the 0.05 dissimilarity tolerance. The largest prediction error was 0.118, and the largest full-gradient error was 11.0 logits. Success on the lower-order tests cannot establish stability at maximum informative orders.

For S01 replicate 1 at order 12, the full rule forecast 1.69 billion combinations. That forecast exceeds the native combination matrix capacity and is recorded as storage-unresolved. The independent numerical reference sequence is pending. The archive keeps exact, random, unresolved and pending conditions separate.

## Simulation and order selection

The study crosses four site counts with three predictor counts. A 12-run orthogonal main-effects design assigns high and low species-pool richness, occupancy and abundance heterogeneity, weak and strong filtering, rare- versus widespread-dominated pools, and independent versus correlated predictors. Each binary factor appears at each level in six scenarios, and all four level pairings of any two binary factors occur three times. The fractional assignments confound some interactions. Each site count and predictor count includes both levels of every binary factor. The refactored niche simulation retains the previous Gaussian environmental gradients and species optima, with independent controls for pool size, occurrence probabilities, rarity mixture and multiplicative abundance variability. The outputs report the realised ecological properties as well as the design levels.

There are 20 independent communities per scenario per cohort, with 240 planned for calibration and 240 for validation. Each cohort uses a separate seed range. The earlier fixed-order results inform the workflow. They use different seed ranges and ecological settings, so their curves and five-draw verification results do not enter these success estimates.

Before any fit, `zeta_order_information()` evaluates the orders from two through the maximum observed species occupancy, excluding any order with only one possible group. Above that bound, no combination can share a species. The study treats candidates as informative when estimated response variance exceeds twice its Monte Carlo standard error, at least one sampled group has shared species, and the sampled diagnostic design is full rank. This is a pre-fit screening rule for this experiment. It does not impose a common maximum order or use prediction scores. Only orders two, three and the highest informative order are fitted. An order serving two roles is fitted once and reported in both relevant role summaries. The earlier campaign used this pre-fit selector. Future empirical runs use the feasibility-based selector.

## Reference, matching and evaluation

For each community and order, the workflow uses exact enumeration for feasible pairs or triplets, feasible exact alternatives, or when it is cheaper than two more reference draws. Elsewhere two independent draws of 32,768 start a doubling sequence. The reference averages a pair only when both fits converge and their full environmental curves and audit predictions agree within 0.01 in their respective units. This is an operational stability test. The pilot budgets and the reference expansion have no imposed numerical cap. Native indexing and process-memory constraints can leave a case unresolved. References, fits and pilot outputs are individually checkpointed.

The candidate tolerances are 0.05 logits for environmental transformations and 0.05 dissimilarity units for original-scale predictions. Two independent pilots estimate numerical variance. A third independent pilot estimates the marginal support intervals used by the supported target, and 8,192 independently drawn configurations evaluate the realised support and response predictions. Each of the ten verification paths is uniform and uses identical prefixes across budgets. A budget common to multiple methods is fitted once per path. Exact alternatives are fitted once and recorded separately.

Position direction is assessed only when the reference change over the full gradient exceeds 0.05 logits in absolute magnitude. Both reference and fitted negligible status are retained. The magnitude metric compares the heights of the anchored position and spread curves. Relative importance is the share of the standard deviation of each predictor's fitted link-scale contribution across the same audit combinations. These descriptive shares do not allocate explained deviance. The ranking check only compares predictor pairs that differ by more than 0.05 logits in contribution standard deviation and contain at least one meaningful reference predictor. All response criteria also report full-gradient curve recovery separately, so a good prediction estimate cannot qualify as an environmental attribution estimate.

The calibration script compares methods at each order role and excludes exact fits from random reliability. It reports the observed random-fit rate and a conservative rate treating unresolved conditions as failures, with uncertainty estimated by resampling independent communities within scenario. The selection uses environmental targets with random evidence in every order role. Among configurations meeting 90% in all three roles, it selects the smallest average of the three median budgets. If every configuration falls short, it freezes the best worst-role recovery rate, labels calibration below target, and breaks ties by budget. If all configurations lack random evidence at an order role, calibration remains unresolved. The validation cohort tests the frozen configuration without adjustment.

## Reproduce

Install the current `multisite` and use an external checkpoint directory. From the repository root:

```sh
ROOT=docs/adaptive-sampling/information-budget/independent-validation
STORE=/path/to/checkpoints
Rscript "$ROOT/checks.R"
Rscript "$ROOT/generate.R" "$STORE"
sh "$ROOT/campaign.sh" "$STORE" calibration /path/to/calibration-results 2
Rscript "$ROOT/calibrate.R" "$STORE"
sh "$ROOT/campaign.sh" "$STORE" validation /path/to/validation-results 2
```

The runner uses at most one higher-order condition at a time and records sampled per-process RSS. To render a snapshot while fits are ongoing, call `Rscript "$ROOT/report.R" "$STORE" calibration /path/to/snapshot`. Figures show an example chosen by order role, case ID and target, without selecting on its recovery rate. The referenced budgets, underlying curves, fitted coefficients, realised ecological properties, audit metrics and failure states are archived separately.
