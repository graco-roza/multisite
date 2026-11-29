# Phase VII: turnover, nestedness, loss and gain

## Question

Which predictors drive the processes the data let us separate?

| Dimension | Parts | Source |
|---|---|---|
| Spatial | turnover, nestedness | Baselga, Sørensen family |
| Temporal | loss, gain | Legendre 2019 |
| Spatiotemporal | loss and gain parts of the change in pair dissimilarity, each homogenising or differentiating | Tatsumi et al. 2021 |
| Spatiotemporal cross | {turnover, nestedness} x {loss, gain} | derived here |

Expansion, contraction and redistribution of pair dissimilarity (Phases III-VI) are kept in their folders. They are no longer targets. The model is diagnostic. Validation is interpolation only, with random site blocks and blocks of dates. Transfer to unseen latitudes is not a criterion, and extrapolation is a limitation.

## Decomposition

The four Tatsumi components sum to the change in Sørensen dissimilarity and equal `ecopart` to about 1e-15. The signs are fixed: loss homogenisation and gain homogenisation are negative, the two differentiations are positive.

The 2x2 cross is our extension. Tatsumi et al. (2021) leave replacement against nestedness open and warn of nonlinear behaviour. Here the Simpson part is split into loss and gain by the quotient rule, with the change in the smaller unique count averaged over the two event orders (losses first, gains first). Nestedness is the remainder. Rows sum to the changes in turnover and nestedness, columns to the Tatsumi totals. The order average is a convention, not a fact about the data. All 14 tests pass (`results/tests.csv`).

## Models

Spatial {shared, turnover, nestedness} and temporal {retained, loss, gain} use a fractional multinomial. The four Tatsumi magnitudes use a log-link ridge quasi-Poisson. The signed cross uses ridge regression. Importance is the held-out Shapley value over predictors, relative to a nuisance model. Negative values are kept. There are no significance tests and no species-specific models.

## Confirmation (100 panels per cell, seeds 510001+, 520001+, 525001+)

All six expectations in `PREDECLARED.md` were met. Expectations 4-6 include outcomes we expected to be poor.

| # | Expectation | Result |
|---|---|---|
| 1 | Driver first in at least 80%, temporal and four components | Met. 87-100% in every cell. The lowest is gain differentiation at effect 2, held-out dates (87%). |
| 2 | Median calibration slope 0.8-1.25 | Met. 0.86-1.05. The lowest is gain differentiation at effect 2, held-out dates. Its 10-90% range over panels is 0.59-0.99. |
| 3 | Cross, driver first in at least 80% at effects 1 and 2 | Met. 99-100%. Agreement with truth is moderate (correlation 0.55-0.81) and skill is 0.15-0.34. |
| 4 | No driver: no predictor above 40%, skill at or below 0 | Met. The highest is 36%. Median skill is negative in every response. |
| 5 | Phase V generator | Met, including the expected failures. See below. |
| 6 | Spatial generator | Met. R leads nestedness in 100% at all effects. R leads turnover at 0.5 (75%). T leads it at 1 (65%) and 2 (98%). |

At effect 0.5 nestedness_loss has slope 0.79-0.82 and correlation 0.40-0.42. Expectation 2 did not cover the cross. Null rows are not informative for slope because there is no driver.

### Phase V generator, where contraction was not recovered

The share of panels in which E2 ranks first. Script 04 shows that E2 dominates losses and gains there.

| Response | 0.5 | 1 | 2 |
|---|---|---|---|
| Temporal loss | 54 | 98 | 100 |
| Loss homogenisation | 51 | 91 | 100 |
| Loss differentiation | 50 | 81 | 79 |
| Temporal gain | 98 | 99 | 93 |
| Gain differentiation | 93 | 92 | 87 |
| Gain homogenisation | 86 | 82 | **28** |
| Turnover loss | 30 | 50 | **16** |
| Turnover gain | 64 | 70 | **33** |
| Nestedness loss | 23 | 27 | **34** |
| Nestedness gain | 39 | 47 | 82 |

Failures and unknowns:
- Losses are not recovered at effect 0.5. The skill is about -0.003.
- Turnover loss and nestedness loss are not recovered at any effect. Skill is negative.
- Gain homogenisation and turnover gain rank E1 first at effect 2 (72% and 67%). This was not predeclared. E1 also causes gains in that generator, so it may be correct. We did not test it, so do not claim recovery there.
- Skill for losses is small even where the ranking is right (loss differentiation 0.001-0.004).

## Swedish lakes (lag 1 year, interpolation)

Skill is the reduction in held-out loss relative to the nuisance model. Full tables are in `lake_importance.csv`. The leading predictor is named where the skill is above 0.03 in both schemes. Ranges run over the two schemes.

| Data | Part | Skill | Leading predictors |
|---|---|---|---|
| Phytoplankton | nestedness | 0.23-0.24 | pH |
| Phytoplankton | turnover | 0.12-0.14 | conductivity and pH |
| Phytoplankton | gain | 0.11-0.12 | pH, then air temperature |
| Phytoplankton | gain homogenisation | 0.12-0.16 | pH, then conductivity |
| Phytoplankton | turnover gain | 0.06 | conductivity and pH |
| Littoral | turnover | 0.25-0.28 | air temperature, then pH and conductivity |
| Littoral | gain homogenisation | 0.09-0.12 | air temperature |
| Littoral | turnover gain | 0.07-0.09 | air temperature |
| Littoral | loss | 0.04-0.06 | air temperature and conductivity |
| Littoral | gain | 0.03-0.05 | air temperature (sites), conductivity (dates) |
| Profundal | turnover | 0.07 | air temperature |
| Profundal | gain | 0.05-0.07 | air temperature |

Other responses are at or near zero, or disagree between schemes: littoral and profundal nestedness, littoral gain differentiation (0.03 over sites, 0.00 over dates), nearly all nestedness parts of the cross, turnover loss and nestedness loss in all three data sets, phytoplankton loss over dates (-0.003), and profundal loss. Phytoplankton gain differentiation is 0.09 over sites and 0.01 over dates. Profundal loss differentiation is 0.05 over sites and 0.02 over dates.

Gains and losses are nearly equal on average (about 0.19 each). Homogenising and differentiating parts nearly cancel. This is why the net change carried so little signal in earlier phases.

### Joint dissimilarity model inside the sampled range

The extended design lowers the deviance over held-out dates in 9 of 9 data set by metric combinations, for all 3 seeds in each (0.4-2.5%). Over random site blocks it is mixed: lower in 4 of 9 and higher in 5 of 9, by -1.3 to +0.4%. It is worse in all 3 seeds for profundal incidence. These gains are small. Excluding latitude is a purpose-driven change of rule made by the authors after seeing the earlier result, so this is not independent evidence for the extended design.

## Limitations

- **Geographic position is not in the lake baseline.** No spatial-distance term was fitted in these models. Random site blocks leave neighbouring lakes in training and test. Air temperature follows latitude, so its importance may stand for geography or anything else that follows latitude. This matters most for the littoral and profundal results.
- The simulated predictors are independent. Attribution under correlated predictors was not tested.
- The gain/loss generator is ours and matches the model's form well. The Phase V results are the harder test.
- Components depend on the initial dissimilarity and richness. These are in the nuisance terms but the dependence is not removed.
- Incidence only. The abundance version (Tatsumi et al. 2022) was not implemented.
- Pairs with an empty site at either date are excluded from the cross.
- Higher orders were not tested. All results are pairwise.
- Attribution is ecological, not causal.
