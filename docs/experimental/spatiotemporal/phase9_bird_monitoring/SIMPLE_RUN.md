# A plain run of the model on the Finnish bird routes

One fit, all data, in-sample, no held-out checks. Climate is FMI. This shows what a new user gets from a simple run. It describes the data and the fit; it does not test prediction.

## 1. What the model does

![schematic](figures/s1_model_schematic.png)

Every pair of surveys gets a dissimilarity, D = 1 − ζ₂ / mean richness. Pairs are spatial (same year, different routes), temporal (same route, different years) or mixed. One regression explains all of them from geographic distance, time gap and the five predictors. Spatial dissimilarity can then be split into turnover and nestedness, and change over time into losses and gains (Tatsumi accounting).

## 2. The data

![data](figures/s2_data.png)

| Item | Value |
|---|---|
| Routes | 566 |
| Surveys (route-years) | 4767 |
| Years | 20 |
| Species | 311 |
| Predictors | Breeding temperature, Breeding rainfall, Forest cover, Wetland cover, Built surface |

## 3. How well does it fit?

![fit](figures/s3_fitted_vs_observed.png)

| q | Comparison | Mean dissimilarity | R2 distance and time only | R2 with environment |
|---|---|---|---|---|
| 2 | spatial | 0.506 | 0.23 | 0.72 |
| 2 | temporal | 0.281 | 0.02 | 0.18 |
| 2 | mixed | 0.505 | 0.24 | 0.63 |
| 4 | spatial | 0.768 | 0.11 | 0.67 |
| 4 | temporal | 0.440 | -0.01 | 0.36 |
| 4 | mixed | 0.772 | 0.12 | 0.60 |

R² here is within each comparison type. Spatial and mixed dissimilarity are explained well once the environment is added (0.23 → 0.72 and 0.24 → 0.63 at q = 2). Temporal dissimilarity between years on the same route stays hard (0.02 → 0.18), though it improves at q = 4 (0.36). All of this is in-sample and therefore optimistic.

## 4. Which predictors matter?

![importance](figures/s4_what_explains.png)

| Predictor | Spatial | Temporal | Mixed |
|---|---|---|---|
| Breeding temperature | 0.122 | -0.024 | 0.049 |
| Built surface | 0.043 | 0.022 | 0.073 |
| Forest cover | 0.035 | 0.016 | 0.064 |
| Breeding rainfall | 0.002 | -0.001 | 0.002 |
| Wetland cover | 0.001 | 0.000 | 0.002 |

Temperature carries spatial comparisons. Forest and built surface matter in all three types. Rainfall and wetland add almost nothing. Lost R² is measured against the overall mean, so values are not directly comparable with Table 2.

## 5. Do the fitted responses follow the data?

![shapes](figures/s6_response_shapes.png)

## 6. Turnover and nestedness between routes

![turnover](figures/s5_turnover_nestedness.png)

| Variable | Turnover (rho) | Nestedness (rho) |
|---|---|---|
| Breeding temperature | 0.68 | 0.16 |
| Breeding rainfall | 0.10 | 0.02 |
| Forest cover | 0.25 | 0.09 |
| Wetland cover | 0.01 | 0.03 |
| Built surface | 0.19 | 0.15 |
| geographic distance | 0.53 | 0.17 |

Between routes, dissimilarity is mostly turnover (mean 0.405) with little nestedness (0.099), and turnover rises with temperature difference and distance.

## 7. Change over time

![change](figures/s7_change_components.png)

| Component | Mean |
|---|---|
| Loss of unshared species (homogenises) | -0.0779 |
| Loss of shared species (differentiates) | 0.0951 |
| Gain of shared species (homogenises) | -0.0925 |
| Gain of unshared species (differentiates) | 0.0774 |

On a given route about 13% of the community is lost and 13% gained from one year to the next. For route pairs the four Tatsumi components are each about ±0.08–0.09 and nearly cancel (net +0.002): species are lost and gained, but the routes do not drift toward or away from each other.

Files: `scripts/10_simple_figures.R` makes every figure and `results/simple_tables.md`; figures are in `figures/s1`–`s7` as PDF and PNG.
