# Dataset 7 (TREAM): benchmark result

Welti et al. 2024 (*Scientific Data* 11:601) and Haase et al. 2023 (*Nature* 620:582). The expectations were written before any TREAM model was fitted (`BENCHMARK_EXPECTATIONS.md`).
Overlap with Dataset 6: 331 of the 1,818 sites (16 studies) are in both; results are shown for all sites and for the sites **not** in Dataset 6, which is the independent evidence.

**Design.** Combinations of sites are formed only within a study (the descriptor states that raw data are not comparable across projects); studies with fewer than 5 sites were left out (25 studies, 1,765 sites; 20 studies,
1,428 sites without Dataset 6). Family-level incidence; 12-month temperature and precipitation and upstream crop and urban cover (site-year), dam impact, elevation and stream order (site level). Duplicate locations named in the
descriptor were removed. Unpenalised, in sample, no cross-validation, no tests. One model for Europe per interval, every study, pair of dates and combination weighted equally. Scripts 01 and 02 and `results/` reproduce everything.

**Published trends reproduced.** 70.4% of sites gain richness (published 70%) and 60.2% gain abundance (61%). Our unweighted mean slopes are about twice the published hierarchical estimates. The driver associations are only partly
reproduced with simple least squares (higher mean temperature, precipitation increase and dams agree; warming, cropland and urban cover do not), which is why the classification is "partially retrieved".

**What the decomposition adds.** The paper reports richness and abundance trends, not spatial homogenisation. Across 25 studies the net change in dissimilarity is close to zero (annual +0.0013, five-year -0.0046, ten-year -0.026)
while the gross change is large (0.38 to 0.45): homogenising and differentiating changes are almost equal (0.189 and 0.190), so 99.7% of the annual gross change cancels (94% over ten years). Half the studies are net homogenising and half net
differentiating. The picture is the same without Dataset 6 and without Denmark (whose genus-to-species switching could mimic change).

**Environmental compensation.** Unlike Dataset 6, TREAM has predictors that change within a site (temperature about 0.6 °C and precipitation about 114 mm in a typical site; upstream land cover hardly changes). The fitted environmental
contributions are small against the observed gross change (0.2% annual, 1.5% five-year; flagged negligible), but they cancel strongly: 35% annually and 97% over five years, mostly between predictors. Over five years urban change pushes towards
homogenisation while temperature and cropland change push towards differentiation. They explain only about 5% of the observed net change, so this is a descriptive pattern of fitted associations, not a cause. Context effects are clearer than change effects:
warmer sites are more differentiating (interquartile contrast in initial temperature, 4.4 °C: net +0.015 annual), higher-elevation and higher-order stream sites less so (-0.009, -0.005), and sites in studies with more environmentally different sites differentiate more. Land cover and dams act only as context: they have no supported change curves, and the dam score has a zero interquartile range.

See `results/benchmark_agreement.csv` for each published finding with its classification.
