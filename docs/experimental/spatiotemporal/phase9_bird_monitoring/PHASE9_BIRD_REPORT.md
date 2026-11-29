# Phase IX: Finnish fixed-route bird survey, 2007-2026

First large empirical application of the Phase VI-VIII framework. The Phase VI joint model, the Phase VII/VIII gain-loss accounting and the Phase VIII validation code are reused unchanged. Phase IX adds only the data loader, a grouping overlay for the Shapley analysis (`R/scheme.R`, `R/joint_groups.R`) and the scripts. The main package and earlier phases are untouched.

Read [PREDECLARED.md](PREDECLARED.md) first. It was written before any Phase IX model was fitted, with one disclosed caveat: a preliminary pairwise run on the same data (Phase VII folder) had already been seen. Phase IX is therefore not a blind confirmation.

## Summary

- Spatial dissimilarity among the routes surveyed each year rose slightly. The trend is clear for relative abundance (about +0.0027 per year at q = 2, interval 0.0007 to 0.0048, same sign at q = 2, 3, 4 and 6). For incidence it is +0.0018 per year with an interval that includes zero. There is no sign of homogenisation. The change is small compared with the year-to-year noise and with the strong 2008-2010 dip, when the network was small.
- Matched annual changes are near zero (mean change +0.0014 with standard error 0.0031 at q = 2, incidence), although the four components are large (about 0.08-0.09 each) and cancel. Local annual turnover is large: 0.255 at one year, rising to 0.295 at ten years. Substantial local turnover with stable regional dissimilarity does occur.
- Gains and losses contribute symmetrically. Neither dominates.
- Spatial dissimilarity is the best-predicted response (held-out improvement over nuisance-only models of 0.30-0.43 for turnover and total, 0.36-0.42 for the joint spatial configuration). The temporal configuration is not predicted (skill between -0.27 and +0.10). Matched dynamic components have small skill: 0.06-0.11 for the incidence total and about zero (-0.05 to 0.00) for relative abundance, with the homogenising components better predicted than the differentiating ones.
- Environmental spread explains more than environmental position, and the initial environmental state explains more than its change. Temperature, forest and built surface carry the signal. Rainfall and wetland carry almost none in the configurations where the model has skill. About half of the temperature signal is shared with geography.

## 1. Data

All counts are inner plus outer belt counts. The bird data were supplied by the survey coordinators and are not redistributed here. Predictors come from Earth Engine (ERA5-Land, MODIS MCD12Q1, GHSL) and are in `data/`.

| Item | Value |
|---|---|
| Rows in the survey table | 4,769 (two repeated route-years dropped, the first row kept) |
| Surveys with records | 4,767 on 566 routes in 20 years, 311 species |
| Eligible surveys (all predictors present) | 4,726 on 562 routes, 309 species |
| Missing predictors | 41 surveys (0.86%), temperature and rainfall only |
| Surveys with zero total count | 0 |
| Routes with 8 or more eligible years | 279 |
| Routes with all 20 years | 3 |

Surveys per year range from 138 (2007) to 305 (2015). The network rotates: each year 88-166 routes enter and 83-172 leave, and only 21-172 routes were also surveyed in the previous year. Routes are never dropped for having few years. A missing survey is never treated as an absence. The audit tables are `results/audit_*.csv`.

**Effort and comparability.** Route length is about 6 km (99.2% between 5 and 7 km). Median duration is 268 minutes, median day of year 162 (5-95% range 152-175), median total count 250 individuals and median richness 38. The inner belt holds a median 15.5% of individuals. Day of year is correlated with total count (Spearman -0.44) and richness (-0.53). Duration is correlated with count (+0.27) and richness (+0.33), line length weakly (+0.13). Year is not (-0.03, +0.02). Relative abundance removes the effect of total count but not of survey date on composition. No effort covariate is in the fitted models (the Phase VIII nuisance set is fixed). A sensitivity restricted to the central 90% of dates is in section 3.

**Predictors** (`audit_predictors.csv`): breeding-season temperature (mean 12.8 C, sd 2.4), log rainfall, MODIS forest (mean 0.86, median 0.97), wetland (mean 0.014, 70% zeros) and log built surface. Crop cover is excluded (97% zeros), by a rule fixed before fitting. The largest correlation is temperature with built surface (0.49). Between-route variance shares are 0.71 (temperature), 0.25 (rainfall), 0.89 (forest), about 1.0 (wetland) and 0.82 (built surface). Only temperature and rainfall vary much within routes. Within-route temperature rose by 0.08 C per year.

## 2. Joint dissimilarity and sampling

| q | Spatial combinations | Temporal | Mixed | Observations covered at 1,792 per class |
|---:|---:|---:|---:|---|
| 2 | 5.8e5 | 2.1e4 | 1.1e7 | 53%, 50%, 54% |
| 3 | 4.8e7 | 6.9e4 | 1.8e10 | 65%, 56%, 68% |
| 4 | 3.1e9 | 1.8e5 | 2.1e13 | 73%, 50%, 78% |
| 6 | 7.2e12 | 7.2e5 | 1.5e19 | 75%, 37%, 89% |

The full combination matrix is never built. Each class is sampled separately (stratified), so mixed combinations cannot swamp the others.

**Budget convergence.** The predeclared rule (the next larger budget changes skill by less than 0.01 and keeps rank correlation at least 0.9) was not met by any budget. The largest budgets were therefore used: 512 combinations per date contrast for the matched dynamics and 1,792 per class for the joint model. At those budgets skill was still changing by up to 0.03 (dynamic, q = 6) and 0.045 (joint temporal class, q = 6). Sampling error is therefore not negligible for higher orders. Results are averaged over three sampling seeds where stated (`budget_convergence.csv`).

**Zero sharing** among sampled spatial combinations is 0.2% at q = 2, 0.8% at q = 3, 1.2% at q = 4 and 2.3% at q = 6 (incidence). Saturation of the response (dissimilarity at least 0.99) is about the same. Higher orders are not saturated here.

## 3. Has the metacommunity become more homogeneous or differentiated?

Network-wide spatial dissimilarity uses all routes observed in each year (`trend_network.csv`). Slopes are per year, with 95% intervals.

| q | Incidence | Relative abundance |
|---:|---|---|
| 2 | +0.0018 (-0.0003, 0.0038) | +0.0027 (0.0007, 0.0048) |
| 3 | +0.0018 (-0.0005, 0.0041) | +0.0029 (0.0006, 0.0052) |
| 4 | +0.0018 (-0.0004, 0.0039) | +0.0029 (0.0007, 0.0050) |
| 6 | +0.0017 (-0.0003, 0.0036) | +0.0027 (0.0008, 0.0046) |

The answer does not change with order: the slopes have the same sign and similar size at every order. Dissimilarity levels rise with order (first-year incidence 0.55 at q = 2, 0.88 at q = 6). The series dips in 2008-2010 (the first years, with 138-190 routes) and is flat after that. From 2011 the slopes are +0.0011 (incidence, q = 2, interval includes zero) and +0.0024 (relative, interval excludes zero). Within the central 90% of survey dates (4,360 surveys) the incidence slope is +0.0026 (0.0007, 0.0045), so the incidence result depends on how the survey date is handled (`sensitivity_date_window.csv`). Over this period the matched annual change averages +0.0014 (standard error 0.0031) at q = 2 incidence, +0.0012 (0.0023) for relative abundance, and its sum over the 19 transitions is not distinguishable from zero at any order. The difference between the last and first year of the network series (-0.038 at q = 2 incidence) has the opposite sign to the slope, because 2007 is a high start. Annual matched changes do not telescope into the network change, because the sites differ from year to year. Both estimates are reported in `matched_vs_network.csv` and neither should be read as the other.

## 4. Gains, losses and turnover

Matched annual components at q = 2, incidence (`matched_annual.csv`): loss homogenisation -0.078, loss differentiation +0.095, gain homogenisation -0.093, gain differentiation +0.078. Losses contribute +0.017 net and gains -0.015, so neither drives the change. At q = 6 the components are about half the size (-0.035, +0.042, -0.042, +0.035) and still cancel. Relative abundance gives the same pattern. Over 5 and 10 years the components are slightly larger (q = 2 incidence: +0.103 and +0.106 for loss differentiation), with no change of sign.

Local temporal dissimilarity (the same route at two dates, `local_by_lag.csv`):

| Years between surveys | Pairs | Loss | Gain | Total |
|---:|---:|---:|---:|---:|
| 1 | 2,093 | 0.128 | 0.128 | 0.255 |
| 5 | 1,832 | 0.138 | 0.142 | 0.280 |
| 10 | 1,070 | 0.144 | 0.151 | 0.295 |

For relative abundance the total at one year is 0.262, of which 0.072 is occupancy and 0.190 is numerical change in shares, so most reorganisation is in abundance rather than in which species are present. Relative-abundance gains and losses are equal by construction and are not ranked separately.

Substantial local turnover (0.26 per year) occurs with regional dissimilarity changing by about 0.002-0.003 per year. Both Tatsumi homogenisation and differentiation terms are about 0.08-0.095, in opposite directions.

**Spatial turnover and nestedness** (incidence, q = 2): turnover 0.46 in 2007 and 0.40 in 2026, nestedness 0.09 and 0.11. Nestedness is small and is a minority component at every order. In relative abundance, occupancy is 0.34 and the numerical share is 0.24 at q = 2, and the numerical share grows to 0.58 at q = 6.

## 5. Which predictors explain what

Held-out importance is the Shapley value of the share of squared loss removed (negative values are kept), with geographic terms in the nuisance set. The tables are in `importance.csv`, the figures in `figures/`. Skill is the improvement over the nuisance-only model with the same validation folds. Validation here is held-out dates (three blocks). Held-out routes and latitude bands are in `performance.csv`.

**Spatial turnover and nestedness** (temporal blocks, geography-adjusted). Skill: turnover 0.31-0.33, nestedness 0.03-0.09, total 0.33-0.43 for incidence. Turnover is led by temperature (0.145 at q = 2), forest (0.12) and built surface (0.075). At q = 6 forest leads (0.17), then temperature (0.09). Nestedness has no supported ranking (largest importance 0.05 against skill 0.03-0.09). For relative abundance, occupancy skill is 0.27-0.42 and the numerical share 0.14-0.18.

**Joint model, three comparison configurations** (incidence, q = 2, temporal blocks): spatial skill 0.42 (temperature 0.15, built surface 0.12, forest 0.12), mixed 0.34 (forest 0.16, built surface 0.14, temperature 0.03), temporal -0.001 (no ranking is supported). At q = 6 the spatial skill is 0.36 and the mixed skill is 0.30, with forest leading both (0.20, 0.23). Temporal-configuration skill is at or below zero in 7 of 8 incidence and abundance fits under temporal blocks (down to -0.27). Rainfall and wetland have importance of 0.04 or less in magnitude in the spatial and mixed configurations. Larger values (for example -0.08 for wetland at q = 6) occur only in the temporal configuration, where the model has no skill.

**Dynamic components** (annual contrasts, independent models, temporal blocks): mean skill is 0.159 for loss homogenisation, 0.143 for gain homogenisation, 0.099 for gain differentiation and -0.018 for loss differentiation. At q = 2 the homogenising components are led by temperature (gain 0.098, loss 0.047) followed by forest (0.06 for gain homogenisation). At q = 6 loss homogenisation is led by temperature (0.17) and forest (0.125), and gain differentiation by forest (0.23). Loss differentiation has no supported ranking at any order, and for relative abundance its skill is negative at q = 3, 4 and 6. The total change in dissimilarity is predicted with skill 0.06-0.11 for incidence and between -0.05 and 0.003 for relative abundance (-0.05 at q = 6).

**Local gain and loss** have skill 0.056 (gain) and -0.015 (loss) under temporal blocks, and 0.074 and 0.012 under held-out routes. Forest leads gain (0.04-0.05). No predictor ranking for loss is supported.

Of 90 responses with temporal-block validation, 12 have skill at or below zero (loss differentiation, the temporal configuration and local loss) and 24 are below 0.05. Rankings for these are not reported as findings.

## 6. Position or spread, initial state or change

Using the grouped analyses (`figures/10_position_vs_spread`):
- Joint and static (q = 2, incidence): spread 0.36 against position 0.06 (joint spatial), 0.25 against 0.09 (turnover). At q = 6 the two are closer for turnover (0.165 and 0.14).
- Dynamics: the initial environmental spread (0.00-0.21) and initial position (0.00-0.11) carry the importance. The change in position and the change in spread are between -0.08 and +0.02 for every component and order. So the changes are associated with the initial environmental state, and not with the changing environment, in this data. The land cover predictors barely change within a route and temperature changes only slowly, which limits what a change block can show.
- The optional local-reorganisation block at q = 2 (incidence) raised loss-homogenisation skill from 0.03 to 0.13 but lowered the total from 0.106 to 0.022 and gain differentiation to -0.68. It is not reliable.
- Climate, land cover and built surface in grouped form (`theme` scheme) agree with the single-predictor results: for gain homogenisation at q = 2, climate 0.08, land cover 0.06, built surface 0.02.

## 7. Geographical adjustment

Adding geographic distance, latitude and longitude lowers temperature importance by about half (joint spatial, incidence, q = 2: 0.37 to 0.15; static turnover 0.36 to 0.14) and built surface importance by about a third (0.19 to 0.12). Forest is about unchanged (0.13 to 0.12). Spearman correlation between adjusted and unadjusted rankings is 0.71 (joint), 0.77 (local), 0.83 (dynamic) and 0.85 (static). The top predictor is the same in 76% of dynamic, 46% of static and 23% of joint responses. Rankings are therefore not consistent after adjustment for the joint model. Temperature is partly a proxy for latitude. Conditional on geography, forest and built surface retain their importance. This is a predictive comparison, not a causal separation.

## 8. Validation

- **Held-out dates** are the primary scheme. **Held-out routes** give similar or somewhat higher skill for the dynamic components and the spatial and mixed configurations, and positive skill for the temporal configuration (0.01-0.14) where date blocks fail. This is plausible because date blocks remove whole periods.
- **Latitude blocks** (extrapolation sensitivity) are unstable at higher orders: some skills are near -12 (incidence, q = 6, gain homogenisation and total). They must not be read as performance. For q = 2-4, geographic skill is mostly lower than the other schemes (total change 0.03 against 0.11).
- **Leakage**: held-route folds use disjoint observation identities and date folds prohibit shared dates (Phase VIII design). Training and test combinations are built from separate sets of observations.
- **Rank stability across sampling seeds** (Spearman): dynamic 0.73-0.87, static 0.83-0.96, joint 0.94-0.96. It falls with order for the dynamics and the static partition.
- **Reconciliation.** Independent predictions of the four components violated the endpoint bounds in 0.3-0.8% of incidence rows and 0.1-1.1% of relative-abundance rows. The bounded correction removed all violations. RMSE for total change is unchanged for incidence (0.066 and 0.066 at q = 2) and slightly worse for relative abundance (0.060 to 0.062 at q = 2, 0.036 to 0.039 at q = 6). Both sets are in the tables.
- **RMSE and nuisance-only comparisons** are in `performance.csv` for every fit.

A strong ranking is not a meaningful improvement when skill is near zero. For the dynamic components, only the homogenising components and gain differentiation have meaningful skill.

## 9. Answers

1. **Homogeneous or differentiated?** Neither clearly. Network dissimilarity increased slightly (relative abundance clearly, incidence not distinguishably from zero), and matched annual changes are near zero.
2. **Does it change with order?** No. The sign and size of the slope are stable from q = 2 to 6. The components shrink with order.
3. **Gains or losses?** Neither dominates. Local loss and gain are both 0.128 per year, and the Tatsumi parts are symmetric.
4. **Do incidence and abundance agree?** In sign and in the components, yes. The relative-abundance trend is stronger, local change is mostly numerical, and relative-abundance dynamics are less predictable (total-change skill near zero).
5. **Predictors of spatial, temporal and mixed dissimilarity.** Spatial: temperature, forest, built surface. Mixed: forest, built surface, temperature. Temporal: none supported.
6. **Predictors of homogenisation and differentiation.** Temperature and forest for loss and gain homogenisation. Forest for gain differentiation at higher orders. None for loss differentiation.
7. **Position or spread?** Spread, and the initial state rather than its change.
8. **Local turnover with stable regional dissimilarity?** Yes. Local turnover is 0.26 per year while network dissimilarity moves by 0.002-0.003 per year.
9. **Rankings after geographical adjustment?** Partly. Temperature importance halves. Forest and built surface keep their rank order. The top predictor changes in many responses.

## 10. Limitations

- The network rotates, so network-wide change and matched change measure different things and do not add up.
- Survey date correlates strongly with counts and richness and is not in the models. Relative abundance does not remove it. The incidence trend depends on the date window.
- Land cover is a 500 m MODIS product with little within-route variation (2025-2026 reuse the 2024 map). Built surface comes from five-year snapshots, interpolated. There is no annual human footprint. Crop cover was excluded. Climate is 11 km ERA5-Land. A 3 km buffer around the route centroid stands for the route.
- The budget rule was not met, so sampling error remains, especially at q = 6 and for the temporal class. Only three sampling seeds were run.
- Importance is predictive, shared between correlated predictors and with geography, and is not causal.
- Fitted response curves were not exported by the Phase VIII routines. Figure 11 shows observed binned responses instead.
- Rare species (94 recorded in fewer than 10 surveys) are included, and count-based relative abundance depends on the transect method.
- A preliminary pairwise run on this data was seen before the predeclaration.

## Files

`scripts/` run in order (00 Earth Engine extraction, 01 audit, 02 budget, 03 fit, 04 descriptives, 05 summaries, 06 sensitivity, 07 figures). Raw fits are written to the ignored `raw/` folder and regenerated by `03_fit.R`. Compact results are in `results/` and the thirteen figures, as PDF and PNG, in `figures/`.
