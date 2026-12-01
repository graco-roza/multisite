# zetaGDUM 0.2.0

* `st_partition()` splits the in-sample R2 of the joint model among predictors and space within the spatial, temporal and mixed comparison classes (Shapley values).
* New spatiotemporal models for monitoring data given as three tables (community, predictors, space): `st_combinations()`, `st_model()`, `st_tune_lambda()`,
  `st_bootstrap()`, `st_effects()` and `st_plot()`.
* `st_combinations(response = )` accepts the multi-site GDUM responses: `"total"`, `"turnover"`, `"nestedness"` (presence/absence) and `"relative"`, `"bray_curtis"`, `"balanced"`, `"gradient"` (abundance).
* Change through time: `st_transitions()` compares the same sites at two dates and splits the change in dissimilarity exactly into loss/gain x homogenising/differentiating parts; `st_decompose()` gives net, gross and cancelling change at combination, date-pair and whole-set level; `st_change_model()` explains the four parts from the environment (unpenalised log-link quasi-Poisson, in sample); `st_response()` gives supported response curves in original units; `st_contributions()` allocates the fitted change exactly to each predictor and reports within- and between-predictor compensation. `plot()` methods draw the trajectories, response curves, contributions and compensation, and model performance.
* `st_transitions(metacommunity = )` keeps combinations within regions or basins, uses each one's own survey dates, and weights metacommunities, pairs of dates and combinations equally in one model; decomposition and contributions are reported per metacommunity and overall.
* `st_response(support = )`: the default joint-environment check is now a Mahalanobis distance (the usual univariate-plus-combinational extrapolation check), which supports predictors that vary only among sites or metacommunities; the earlier occupied-bins rule remains available as `support = "bins"`.
* `st_null()`: date-permutation and stationary-sampling null models for the observed homogenisation and differentiation (and, optionally, the environmental model), giving an envelope for the net change, the gross change, the cancellation and their dependence on the time lag.
* Cross-validation by blocks of sites, blocks of years or leaving a predictor out: `st_cv()`, `st_cv_blocks()`, `st_cv_years()`, `st_cv_predictor()`, `st_split_blocks()`, `st_split_years()`.
* Spatial structure can be geographic distance (`lonlat`, `xy`, `distance`) or user-supplied eigenvectors (dbMEM, AEM, ...).
* New example data `st_example` and a vignette on the spatiotemporal workflow.
* Repository cleaned: development material for earlier phases removed; validation notes for the multi-site models moved to `dev/validation/`.

# zetaGDUM 0.1.0

* Zeta diversity with abundance, exact species weights, retention rate and breakpoint, turnover and nestedness components, and multi-site GDUM.
