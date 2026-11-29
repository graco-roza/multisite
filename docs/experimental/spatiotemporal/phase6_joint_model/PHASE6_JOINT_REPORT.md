# Phase VI joint model, report

Methods: [PHASE6_JOINT_METHODS.md](PHASE6_JOINT_METHODS.md). Rules written before the runs: [PREDECLARED.md](PREDECLARED.md) and [PREDECLARED_CONFIRMATION.md](PREDECLARED_CONFIRMATION.md). All numbers are in `results/`. Simulations have 100 independent panels per cell. Attribution is predictive and not causal.

## Conclusions

1. The joint observation space is restored. One fractional-logistic regression covers spatial, temporal and mixed combinations at any order and uses every observed community.
2. **The unified model as specified (M1) does not capture the simulated parameters well enough.** A linear position effect and one lag slope for temporal and mixed combinations are the reasons.
3. **Two additions correct most of it, confirmed on fresh panels and on niche generators not used in development.** These are a curved position effect and a separate lag slope for mixed combinations. The extended design is closer to the truth than M1 in all 27 confirmation cells. Over scenarios A, B and C its calibration slope is within 0.8–1.25 in 39 of 45 cells (M1: 22). Environmental coefficients remain shared by all comparison types.
4. **Contraction is recovered from local turnover, not from change in pair dissimilarity.** The true driver ranks first in 95–100% of panels from local turnover. From pair change the failure persists at every budget and effect when all processes are active (8–35%, chance 25%).
5. **What still fails:** amplitudes of local contributions at the strongest effect, weak contraction effects, held-out sites with unimodal niches, forward and held-out-date temporal slopes in some generators, and transfer of the extended design to unseen latitudes in the lakes.
6. Adding local environmental reorganisation T works in the simulation built for it and does not improve the lake process models. It is not retained there.

## Acceptance checks

87 of 87 mathematical checks pass (`mathematical_validation.csv`). They cover exact Sørensen and relative Bray–Curtis, exact agreement with native spatial MS-GDUM, classification, orders above two, permutation invariance, incomplete observations, predictions in [0,1], process additivity, and no attribution without a matched reference. All 379,870 joint prediction scores summarised in `validity.csv` come from predictions between 0.023 and 0.999. No row-level standard errors or tests are used.

## Moths

All 282 trap-years give 39,621 pairs: 1,551 spatial, 2,719 temporal and 35,351 mixed. Phase V used 1,551, 268 (consecutive only) and 0. Mean Sørensen dissimilarity is 0.538, 0.312 and 0.556. No environmental model is fitted.

## Predeclared simulations, original model

| Expectation | Outcome |
|---|---|
| A: S1 first for spatial comparisons | Yes in held-out dates and forward (100%). **No for held-out sites (55%)** |
| B: T1 first for temporal comparisons | 100% held-out sites, 94% held-out dates, 84% forward |
| C: S1 first for spatial, T1 first for temporal, both positive for mixed | Spatial 97–99% in dates and forward, **50% in held-out sites**. Temporal 100, 98 and 81%. In mixed pairs the two drivers share first place and noise never ranks first |
| G: null importance centred at or below zero | Yes. The largest mean importance is 0.00008, in cross-entropy units |
| D: no partner-pair skill without T | **No.** Skill is 0.17–0.19 in 99–100% of panels. The size of a possible exchange equals the initial spread of the pair, so spread predicts it in part |
| D: T improves partner pairs only if strength is positive | Yes. With T skill is 0.69–0.80, and about −0.01 at strength zero |
| D: random pairs | Near zero. T improves 63–70% of panels at full strength |
| E: open question on contraction | **The failure persists** (below) |
| H: every community with complete predictors is used | Yes, at every missingness rate. Rankings change little (C, held-out dates: T1 first for temporal in 93–97%) |
| M1 may lose to M0 | It does, for temporal pairs in held-out sites and dates in nearly every panel. Spatial differences are small |
| M3 trigger | Met in every simulated scenario. **M3 is not retained in any simulation or lake cell** |

Importance for held-out sites in scenario A has a wide range around zero (Figure 5) because M1 cannot describe the curved position effect. Forward and held-out-date importance of T1 for spatial comparisons is negative in B.

**Order.** At q = 3, 4 and 6 driver rankings for held-out sites weaken with order: T1 ranks first for temporal combinations in 99%, 90% and 46% of panels. In held-out dates the temporal ranking moves from T1 to S1 (65%, 44%, 14% T1), which is not the simulated driver of temporal change. Temporal block widths differ by order, so this is descriptive. At q = 6, 16% of mixed combinations share no taxon. Higher-order temporal attribution is not validated.

**Numerical change (F).** E1 ranks first for the numerical block in 96% and 99% of panels at effects 1 and 2.

### Contraction from change in pair dissimilarity

True driver ranked first, all processes active, with T:

| Effect | Expansion, budgets 32 / 128 / 384 | Contraction, budgets 32 / 128 / 384 |
|---|---|---|
| 0.5 | 44 / 55 / 76% | 18 / 23 / 23% |
| 1 | 90 / 97 / 100% | 11 / 33 / 35% |
| 2 | 100 / 100 / 100% | 9 / 9 / 8% |
| Null | 30 / 19 / – | 16 / 22 / – |

Budget does not fix it. With only contraction active, recovery is 58%, 81% and 15%. The strongest effect is worse because importance is clearly negative there (mean −0.09 at effect 2). The realized contribution of E2 is not small: it accounts for 24–79% of the variance of the contraction block under common random numbers. But it is mostly unpredictable, because shared and unshared losses act on the pair in opposite directions. In four development panels 5.5% of the variance of the contraction contribution at effect 1 was explainable at all.

## Fresh-seed confirmation

### Joint design

Development used seeds 90001–97508 and one niche generator. The confirmation uses seeds 420001–420100. The extended design has lower RMSE to the true expected dissimilarity in **27 of 27** cells, three comparison types by three schemes by three generators. Two generators, one-direction and unimodal niches, were new.

| Scenario (mean over cells with varying truth) | M1 r | Extended r | M1 RMSE | Extended RMSE | M1 captured | Extended captured |
|---|---|---|---|---|---|---|
| A, spatial filter | 0.63 | 0.90 | 0.061 | 0.027 | 5 / 9 | 9 / 9 |
| B, temporal filter | 0.65 | 0.91 | 0.060 | 0.032 | 1 / 9 | 6 / 9 |
| C, both (three generators) | 0.83 | 0.92 | 0.060 | 0.042 | 16 / 27 | 24 / 27 |
| G, null (temporal only) | 0.88 | 0.96 | 0.060 | 0.016 | 1 / 3 | 3 / 3 |

Captured means a calibration slope of 0.8–1.25. The truth does not vary for spatial and mixed pairs of the null, so those slopes are undefined and not counted.

Cells the extended design **misses**: B mixed in held-out sites (0.79) and dates (0.77), B temporal in held-out dates (1.44), C logit temporal in dates (1.31), C unimodal temporal in dates (1.36) and C unimodal spatial in held-out sites (0.74). Most are held-out dates, where T1 can fall outside the training range. That is a likely cause and was not tested separately.

*Predictor ranking.* Scenario A, held-out sites, now ranks S1 first in 100% of panels (M1 60%) and B ranks T1 first for temporal pairs in 100% in both schemes. In C with logit niches S1 ranks first for spatial pairs in 46% (held-out sites) and 63% (held-out dates) of panels, against 48% and 99% with M1. T1 is a true driver of spatial pairs in C because its value on a date moves every community, so both drivers are real and their order is not a recovery test, but **the predeclared expectation that S1 comes first is not met**. Noise predictors never rank first in C with the extended design. In the null the largest mean importance is 0.003.

*Type-specific spread* improves RMSE in 23 of 27 cells and gives captured slopes in 43 of 45 cells, but not in spatial comparisons of held-out sites (all three generators) and held-out dates (logit). By the predeclared rule it is **not confirmed**. It is reported, not adopted.

*Known parameters.* Data generated by the extended model with shared observation effects give unbiased estimates at a penalty of 1e-4. The spread curves have a bias of about 1% (S1 −0.014 of 1.07, T1 −0.010 of 0.97), and position and curvature coefficients are within 0.003 of the truth. Individual spline coefficients have wide sampling ranges (±0.1–0.2) because they are correlated, so only the curve should be read. **At a penalty of 1e-2 estimates shrink**: spread and position by 10–17%, curvature by 20%, and lag and configuration terms by about 60% or more. Read parameters from lightly penalised fits. Nested tuning can choose heavier ones.

### Local composition model

| Effect | Captured slopes, of 6 (linear Phase V) | Correlation with truth, held-out dates: expansion / contraction | Forward slope: expansion / contraction |
|---|---|---|---|
| 0.5 | 4 (0) | 0.46 / 0.33 | 1.03 / 0.74 |
| 1 | 6 (3) | 0.78 / 0.75 | 0.90 / 0.82 |
| 2 | 3 (1) | 0.69 / 0.66 | **0.59 / 0.52** |

- RMSE to truth is lower than the linear model in all 18 effect-by-scheme-by-process cells and in the null. **Confirmed.**
- E2 ranks first for contraction in 95–100% of panels and E1 for expansion in 96–100% (excess cross-entropy). In the null the true driver ranks first in 20–29%. The linear model on the same local response also ranks E2 first in 80–100%, so **the response is the main correction and the new model mainly adds accuracy and calibration**.
- At effect 0.5 contraction is weakly predictable, and its amplitude is not captured (0.78 and 0.74).
- At effect 2 amplitudes are over-predicted forward. On development panels the share of absent sites among expanding taxa falls from 52% to 17% over 30 surveys, and occupied sites among contracting taxa from 49% to 17% (`state_pool.csv`). The same environment then produces less change late than early (`state_calibration.csv`). The model sees log initial richness but not this pool. A richer state was tried on development panels. It helped at effect 2 and hurt at 0.5, and was rejected.

## Swedish lakes

Dissimilarity is highest for mixed pairs: phytoplankton 0.58 spatial, 0.48 temporal, 0.64 mixed. Littoral 0.60, 0.46, 0.63. Profundal 0.69, 0.46, 0.70. Of 2,695–2,844 observed communities per assemblage, all but two have complete predictors and are eligible.

**M1 against M0 and nuisance.** M1 is within a few percent of M0 on the same rows and wins some comparisons and loses others. It beats nuisance in all held-out dates and forward folds (squared-error gain 7–25%). For held-out latitude bands the gain is 3–24% and only 67–100% of folds improve. M3 is not retained anywhere. Natural weighting fits temporal pairs worse.

**Attribution.** For held-out dates and q = 2 incidence, pH leads for phytoplankton (0.13) and air temperature for littoral (0.16) and profundal (0.04) assemblages. The same leaders hold in forward folds. In temporal comparisons importance is small and often near zero (Figure 5). Importance declines with order, and some predictors turn negative at q = 6.

**Process models.** Net change is predicted with r = 0.38–0.55 for held-out dates, while changes implied by the joint model correlate with it at about zero. The two models estimate different things and are not interchangeable. Expansion and contraction of pair change are predicted worse than nuisance in most cells. Numerical change is the most predictable (0–5%) and redistribution follows. **T does not pass its retention rule**: it is worse in 23 of 27 cells and the gains are below 1%.

**Local composition model.** Contraction of local turnover is predicted better than nuisance in 7 of 9 cells, 3–13% for littoral lakes (mainly air temperature). Phytoplankton in held-out lakes gets worse for redistribution (−13%). Expansion is not predictable in most cells (best 4%).

**Extended design.** There is no truth here. Held-out dates and historical-to-future prediction improve in all nine order-2 dataset-by-response combinations, by about 1% of RMSE or less. Held-out latitude bands get worse for littoral incidence (0.106 to 0.115) and turnover, and for all profundal responses (incidence 0.195 to 0.210, turnover 0.260 to 0.281). By the predeclared rule it is **preferred only for littoral and phytoplankton abundance** (2 of 18 dataset-by-response-by-order cells). Curved position extrapolates badly to unseen environments. Elsewhere the original M1 remains the reported lake model, and the leading predictors do not change (air temperature, or pH for phytoplankton).

## What to use

- Simulated and within-support estimation: the extended design with a light penalty. State the penalty used.
- Prediction at new sites or latitudes in the lakes: the original M1, with curvature off.
- Driver attribution of contraction or expansion: local turnover with the local composition model. Do not use change in pair dissimilarity for contraction.
- Read forward amplitudes as upper limits when driver effects are strong. Report driver ranks with their null shares.

## Limits

- Simulations have one spatial and one temporal driver, 40 sites and 15 times (local: 60 sites and 30 surveys). Recovery in real networks with correlated drivers is not established.
- The local composition model is pairwise and applies to local turnover only.
- Orders above 2 are exercised, not validated, for temporal comparisons.
- The stGDMM supplement could not be inspected. No part of that model is used.
- The confirmation rules were written by the same agent who developed the fixes, before the fresh seeds ran. Development and confirmation seeds are disjoint. The one-replicate timing run of `09_recovery_joint.R` used confirmation replicate 1, and its scores were not used for development.

## Figures

1 complete matrix, 2 coverage, 3 lake curves, 4 prediction by type, 5 importance by type, 6 reorganisation, 7 process recovery, 8 higher orders, 9 previous against corrected, 10 lake attribution, 11 joint recovery, 12 known parameters, 13 local recovery. Figure 4, 5 and 7–9 show the predeclared original model.
