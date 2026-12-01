# zetaGDUM 0.2.0

* New spatiotemporal models for monitoring data given as three tables (community, predictors, space): `st_combinations()`, `st_model()`, `st_tune_lambda()`,
  `st_bootstrap()`, `st_effects()` and `st_plot()`.
* `st_combinations(response = )` accepts the multi-site GDUM responses: `"total"`, `"turnover"`, `"nestedness"` (presence/absence) and `"relative"`, `"bray_curtis"`, `"balanced"`, `"gradient"` (abundance).
* Cross-validation by blocks of sites, blocks of years or leaving a predictor out: `st_cv()`, `st_cv_blocks()`, `st_cv_years()`, `st_cv_predictor()`, `st_split_blocks()`, `st_split_years()`.
* Spatial structure can be geographic distance (`lonlat`, `xy`, `distance`) or user-supplied eigenvectors (dbMEM, AEM, ...).
* New example data `st_example` and a vignette on the spatiotemporal workflow.
* Repository cleaned: development material for earlier phases removed; validation notes for the multi-site models moved to `dev/validation/`.

# zetaGDUM 0.1.0

* Zeta diversity with abundance, exact species weights, retention rate and breakpoint, turnover and nestedness components, and multi-site GDUM.
