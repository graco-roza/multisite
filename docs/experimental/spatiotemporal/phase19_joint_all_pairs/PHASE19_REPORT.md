# Phase XIX: one joint model per dataset on all site-time pairs

Branch `experimental/spatiotemporal-gdum`. [Methods](PHASE19_METHODS.md). Figures in `figures/`, tables in `results/`.

## What was done
One regression per study, fitted once on all pairs of observed site-date communities (order 2, incidence, Sørensen dissimilarity). The 65 non-marine studies of Phase XVII were used, with the Phase VIII `st8_joint` configuration: class-balanced weights, position and spread splines for temperature, precipitation, woody and human-dominated cover, curvature, class-specific lag, haversine geographic distance plus mean latitude and longitude. No windows and no temporal contrasts: spatial pairs (same date, different cells), temporal pairs (same cell, different dates) and mixed pairs (different cell and date) enter together. Fits are in-sample (ridge penalty 1e-4, effectively unpenalised). All 65 fitted, none failed.

Pairs: a comparison class is enumerated completely when it has at most 30,000 pairs (spatial 77% of studies, temporal 97%, mixed 60%); otherwise 30,000 pairs are drawn uniformly. A rerun at 10,000 pairs gives the same picture (rank correlation of study-level explained variance at least 0.998, of predictor shares at least 0.99, same sign of the fitted spread effect in 98% of cases).

## Answers
**1. How much do time, space and space-time explain?** (median over 65 studies, share of class-balanced dissimilarity variance; interquartile range in brackets)

| | share |
|---|---|
| Everything the full model explains (in-sample) | **50.5%** (35–66%) |
| of which lag, pair type and geography, without environment | 43.6% (28–53%) |
| of which the four environmental predictors | **6.0%** (3.8–9.5%) |
| Variance that sits between comparison types | 28% (18–38%) |

Between comparison types: temporal pairs (same cell, different years) are much more similar (mean dissimilarity 0.27) than spatial (0.55) or mixed (0.56) pairs. This is by far the largest single feature of the data and it is "pair type".

Inside the model without environment (exact Shapley split, all pairs): **space** (distance and position) 20% (14–28%), **pair type** 11% (7–15%), **time** (lag) 8.6% (5.6–11%). Space is about twice as large as time.

By comparison type, the full model explains of the dissimilarity variance within that type:

| | Space (spatial pairs) | Time (temporal pairs) | Space-time (mixed pairs) |
|---|---|---|---|
| Lag, class and geography only | 13.8% | 8.1% | 13.1% |
| Full model | 30.5% | 18.2% | 28.4% |
| Environment increment (in-sample) | 9.4% | 8.4% | 9.2% |
| Share of the explained total carried | 24% | 49% | 26% |

The 49% for temporal pairs is mostly the between-class difference above, not a stronger within-class fit; within-class the temporal fit is the weakest.

Terrestrial studies are explained better than freshwater ones (space: full model 44% against 20%; time: 25% against 11%; space-time: 42% against 19%).

**2. Does the environmental part generalise?** The in-sample numbers above are optimistic. Phase XVI scored the same configuration on held-out year blocks (budget 300). Environmental gain in squared error, relative to lag, class and geography only, medians: spatial 11.4% in-sample against 6.3% held-out (positive in 81% of studies), space-time 10.7% against 6.2% (83%), time 8.1% against 0.5% (56%). Environment helps out of sample for pairs across space and across space-time, about half of the in-sample gain survives, and it adds nothing for same-cell pairs across time. Phase XVII found the opposite for annual **change** (held-out skill of the dynamic components was negative or zero), so static dissimilarity is predictable from environment where change is not.

**3. Which predictors drive the main direction?** I read "direction" as the sign of the effect of an environmental difference on dissimilarity (more differentiation or less). Two things are reported: the share each predictor carries (exact Shapley over the 16 coalitions) and the direction (the fitted spread terms evaluated on the pairs: top against bottom quartile of the pair's absolute environmental difference, in logit units).

- **Shares, all pairs:** woody cover 31%, human-dominated cover 29%, temperature 27%, precipitation 10% (medians; the three leaders overlap heavily). No predictor dominates: the leader ranks first in 28–39% of studies, precipitation in 6–20%. Human cover ranks first most often for space-time pairs (39%), temperature for space (34%) and time (32%).
- **Direction:** only **temperature** is consistent. After conditioning on lag and geography, pairs that differ more in temperature are more dissimilar in **83% (space), 85% (time) and 83% (space-time)** of studies; median effect +0.17, +0.07 and +0.19 logit. For precipitation, woody and human cover the fitted direction is positive in only 52–63% of studies (a coin flip).
- **Raw associations are positive for nearly all predictors** (73–95% of studies for spatial and space-time pairs) because environmental differences grow with distance. Precipitation drops from 91% positive (raw, spatial) to 52% once geography is in the model, so its raw signal is distance in disguise.
- **Time pairs:** the environmental share rests mainly on temperature, woody cover and human cover; the direction signal is weaker (temperature effect +0.07 logit).

**4. Caveats.**
- The model is a diagnostic instrument. The fits are in-sample; pairs are strongly dependent (the effective sample is the number of site-date observations, median 175, with 18 of 65 studies below 100). Studies with fewer observations show larger in-sample environmental shares (Spearman −0.36 with the number of observations), the usual sign of overfitting.
- The environmental share (6.0%) is small. Even in the best studies (S229, S644) it reaches 36–46%, but those are single studies.
- No significance tests, no hierarchical meta-analysis; the study is the unit, medians are used throughout.
- "Direction" here is about static dissimilarity versus environmental difference. It is not the homogenisation direction of Phases XVII and XVIII, which are about change over time.

## Deliverables
`results/`: `class_explained.csv`, `study_partition.csv`, `predictor_accounting.csv`, `nuisance_accounting.csv`, `model_diagnostics.csv`, `insample_vs_heldout.csv`, `summary_*.csv`, and the 10,000-pair sensitivity `*_b10000.csv`. `figures/`: fig1 variance explained, fig2 predictor shares, fig3 direction, fig4 in-sample against held-out, fig5 space versus time. Scripts `12_run_pairs.R`, `13_summary.R`, `14_figures.R`; code `R/st20.R`.
