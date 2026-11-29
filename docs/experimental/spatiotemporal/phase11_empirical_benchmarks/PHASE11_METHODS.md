# Phase XI methods

Independent empirical validation of ST-MS-GDUM on published homogenisation benchmarks. The model is frozen. No change to the package, the manuscript or main.

## Reused code (unchanged)
Phase VI joint model (`st6_*`), Phase VII/VIII accounting, regression and validation (`st8_data`, `st8_account`, `st8_design`, `st8_validate`, `st8_reconcile`, `st8_shapley`, `st8_joint`). Phase XI adds data loaders, a generic runner (`R/bench.R`) that calls those functions, and the scripts.

## Definitions used
- Incidence: Z_q(C) = sum over taxa of the product of presences over the q communities in C; D_I(C) = 1 - Z_q(C)/mean richness of C.
- Relative abundance: D_A(C) = 1 - sum over taxa of the minimum relative abundance over C.
- Comparison types: spatial (different sites, same time), temporal (same site, different times), mixed.
- Dynamic accounting for matched combinations: change in D equals loss-homogenisation + loss-differentiation + gain-homogenisation + gain-differentiation (Phase VIII). Signs are checked (loss_hom <= 0, gain_hom <= 0, loss_dif >= 0, gain_dif >= 0) and the identity is checked to machine precision for every contrast. Gross homogenisation H = -(loss_hom + gain_hom), gross differentiation F = loss_dif + gain_dif, net = F - H. Shares are computed inside H and inside F and never divided by the net.
- Loss and gain wording: losing a species that is not shared (found at one site of the set) homogenises; losing a shared species differentiates; gaining a shared species homogenises; gaining an unshared species differentiates.
- Held-out predictive Shapley importance: V(U) = 1 - loss_test(U)/loss_test(empty set), with negative values kept; geography is part of the nuisance set in the adjusted version and removed in the unadjusted version, which gives the before/after comparison.

## Dataset A (Magurran et al. 2015)
Acquisition: `scripts/01_download_fish.R` (DATRAS web service, SWC-IBTS 1985-2010 and SCOWCGFS 2011-2013, quarter 1), `scripts/02_prepare_fish.R`, `scripts/03_fish_panel.R`, `scripts/04_fetch_sst.R`. Manifest with byte counts, MD5 and access date: `data_manifest/`.
Reconstruction: valid hauls, 1992 and 1995 dropped, 35 rectangles with at least 20 sampled years, CPUE per 1-h tow, absent from a valid catch = absent, unsampled rectangle-year = unobserved.
Original-analysis reproduction: `scripts/05_reproduce_fish.R` (nine latitude bands, equal-effort rarefaction, Jaccard and Bray-Curtis, OLS trend, median distance-decay slope, turnover share, temperature).
ST-MS-GDUM: `scripts/06_run_fish.R`, unit = rectangle-year rarefied to one haul, orders 2, 3, 4, 6, incidence and relative abundance, predictors sea temperature and log depth, coordinates for the geographic terms. The combination budget is 400 combinations per class at orders above 2 (all combinations at order 2 for the dynamic accounting).
Trajectories: yearly mean spatial dissimilarity, mean local richness, raw zeta, turnover and nestedness (or occupancy and numerical change), for all observations and for matched spatial support (rectangles sampled in at least 25 years). Dynamic accounting for annual transitions (lag 1) and for endpoint contrasts at lags 10 and 20; annual transitions do not telescope when the matched set changes, and both are reported.
Validation: held-out year blocks (3), forward blocks, held-out site blocks (random and geographic).

## Not done in this run
- Dataset C: Dryad blocked scripted downloads and the files were not obtained (see PREDECLARED.md). Dataset B was saved by hand.
- Environmental regression of dynamic components on matched position and spread with position-versus-spread and initial-versus-change Shapley groupings: the runner reports importance per environmental variable. Grouping by position, spread, initial state and change needs a grouping overlay on the design columns; Phase IX has one for the bird work (`phase9_bird_monitoring/R/scheme.R`) and it is not yet connected to Phase XI.
- Original ICES temperature series (substituted by HadISST, declared).

## Dataset B (Wayman et al. 2024)
Loader and accounting: `R/bird_input.R`, `scripts/07_reproduce_birds.R` (port of the original `ecopart.multi`, compared with `data_30km.csv`, with rows paired by position as the original code does and by hectad name), `scripts/08_run_birds.R` (all within-region q-subsets, matched across the two atlas periods, Phase VIII accounting, per-species contributions split by sign, specialisation quartiles), `scripts/09_birds_regression.R` (Phase VIII quasi-Poisson ridge components, reconciliation and held-out Shapley importance with a region-block fold constructor that drops training regions sharing a hectad with a test region; predictors are regional change values only). Inputs live outside the repository under `ST11_DIR/B_archive`.

## Other scripts
`scripts/10_fish_position_spread.R` (Phase IX grouping overlay for position, spread, initial and change blocks), `scripts/11_figures.R` (figures 1-10), `scripts/12_summaries.R` (held-out RMSE, reconciliation, rank summaries), `scripts/13_fix_bird_s7.R` (corrected loss labels in the Phase IX figure s7). Region-level and pair-level tables are regenerated by the scripts and are not committed (`results/B_region_components.csv` is regenerated by `08_run_birds.R`; `11_figures.R` needs it for figure 1).
