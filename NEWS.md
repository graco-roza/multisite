# multisite 0.1.0

* `zeta_order_information()` now calculates the combinations for models from the number of predictors, the smallest explained variation of interest (`min_r2`) and the agreement with a model fitted to all combinations (`agreement`). This replaces the fixed factor of four (`model_factor`). `msgdum_combinations()` gives the same number without data.

* `plot(zeta_species(x), type = "occupancy")` shows the abundance-occupancy relationship and the taxa that carry shared composition. `zeta_species()` now returns the occupancy and local abundance of each taxon.

* Position effects now have intervals without a bootstrap in `msgdum_effects()` and `plot()`. They are calculated from the influence of each site on the fitted model, and replace the percentiles of bootstrap refits, which were too narrow at high orders.

* `msgdum_wald()` tests whether the spread and position of each predictor differ from zero. Position is tested from the fitted model alone. Spread uses the site bootstrap, as in the bbgdm package.

* `msgdum_precision()` reports how closely a fitted model agrees with the model fitted to all combinations, and how much wider its bootstrap intervals are because combinations were sampled.

* `msgdum_bootstrap()` has the arguments `n_sets`, for more combinations per refit than the model used, and `checks`, for the refits that measure the variation due to combinations.

* `zeta_gradient()` and its plot show how occupancy-associated dissimilarity and abundance heterogeneity change as the sites of a group become environmentally more different, for one or several orders.

* `plot(models, standardise = TRUE)` and `msgdum_effects(models, standardise = TRUE)` standardise position and spread effects for the number of sites, so that zeta orders can be compared on common axes.

* Plots no longer contain explanatory text, so that it can be written in the caption of a document. The help pages explain the symbols. Model plots have panel letters.

* A two-page cheat sheet shows the main functions with their figures.

* `plot(lczd(...), type = "surface")` maps LCZD as a surface interpolated between sites, for one or several orders.

* New plots for variance partitions at several orders: `plot(partitions, type = "orders")` follows the variation explained by each predictor, and `type = "shares"` is a heatmap of the percentage of the explained variation due to each predictor. `summary(partitions)` returns the numbers.

* `plot(model)` now shows the GDM display by default for `msgdum()` and `msgdum_components()`: spread as rising I-spline curves named at their ends, with dots at the observed values, position as a forest plot in the same colours, and geographic distance in its own panel. Several orders use one row each. `overlay = FALSE` gives one panel per predictor.

* `msgdum_components()` has a `position` argument and fits linear position by default, as `msgdum()` does. Its total dissimilarity is now the same model in both functions. Use `position = "nonlinear"` for the earlier cubic curves.

* `msgdum_bootstrap()` and `msgdum_variance_partition()` accept models from `msgdum_components()`. The partition shows how much each predictor explains of total dissimilarity, of its occupancy-associated part and of abundance heterogeneity.

* `epa_lakes$environment` also has calcium, chloride, sulfate and silica from the public EPA water chemistry.

* `msgdum()` and `msgdum_components()` accept several zeta orders and return one model per order. With `sampling = zeta_order_information(...)` and no `order`, they fit the recommended orders. `msgdum_bootstrap()`, `msgdum_effects()`, `msgdum_variance_partition()`, `msgdum_cv()`, `msgdum_importance()`, `summary()` and `plot()` accept the result.

* Arguments now have the same names in all exported functions, such as `community`, `environment`, `order` and `n_sets`. `coords_dist()` is now `site_distances()`, `msgdum_site_partitions()` is `msgdum_folds()` and `zeta_rarity_pool()` is `simulate_species_pool()`. The former names no longer work.

* The order column of `zeta_diversity()` is now `order` instead of `k`. `simulate_metacommunity()` returns `community`, `environment` and `coordinates`.

* Bootstrap, cross-validation, importance and sampling-plan results print a short summary.

* `zeta_order_information()` reports the largest order worth modelling (`max_model_order`) and what limits it. Orders need at least 15% of combinations sharing a species (`min_sharing`) and at least 15 combinations without a site in common (`min_groups`). No model is fitted.

* `msgdum()`, `msgdum_start()`, `msgdum_budget()` and `msgdum_sampling()` now fit linear environmental position by default. Use `position = "nonlinear"` for cubic position curves, the former default.

* Adds `msgdum_variance_partition()`, which divides explained deviance among predictors by the variance of their fitted contributions. With `msgdum_bootstrap()` results it repeats the partition for every draw, which shows whether the sites separate two predictors.

* `plot(model, type = "gdum")` draws all spread curves on one scale and prints the sum of I-spline coefficients. `msgdum_effects()` returns it as `magnitude`.

* MS-GDUM fits are no longer penalised by default. `ridge` is now 0 in `msgdum()`, `msgdum_components()`, `msgdum_fit_components()`, `msgdum_validate_components()`, `msgdum_start()` and `msgdum_budget()`. The former default of 0.001 suppressed environmental effects at higher orders, so refitted models can differ from earlier results.

* `zeta_order_information()` now recommends how many site combinations to use when fitting models at each zeta order, and which sampling method needs the fewest. It fits no model itself. `environment` is optional. The result can be passed as `sampling` to `msgdum()`, `msgdum_components()` and `zeta_partition()`, or expanded with the new `zeta_sampling_sets()`. Its former model-precision arguments (`pilot_sets`, `support`, `level`, `safety`, `error`) are removed. Use `msgdum_information()` for the precision of MS-GDUM transformations.

* Lets adaptive MS-GDUM sampling reach the full combination population by default. Coverage audits process batches, and site-level Bayesian bootstrap refits can run in parallel at the fitted combination budget.

* Places the public EPA chemistry, physical, land-cover and climate variables and ecoregion in `epa_lakes$environment`, aligned with the original 1,077 sites.

* Uses repeated adaptive budgets and independent audits for MS-GDUM fits and cross-validation. Adds fold-level prediction diagnostics and redesigned sampling and observed-versus-predicted figures.

* Adds the complete 1985 Barro Colorado Island quadrat dataset for the local distinctiveness vignette.

* Adds exact local marginal loss with occurrence- and abundance-associated components, along with conditional retention plots.

* Checks compositional closure at set and summary level, adds component trajectories, and uses a common component palette.

* Adds first-order rescaling and the established `zetadiv` richness normalisations to `zeta_diversity()`. Retains the exact raw defaults and distinguishes enumerated from sampled normalised orders.

* Bundles `epa_lakes`, the EPA National Lakes Assessment 2017 macroinvertebrate data, and uses it throughout the handbook.

* Standardises the environmental model functions under `msgdum_` and the diversity, decomposition and sampling tools under their corresponding families. `lczd()`, `local_retention()`, `zeta_diversity()` and `zeta_species()` incorporate the options from the superseded entry points.
* Rewrites the six introductory chapters as an ecological handbook and compares prediction across zeta orders on matched site partitions.

* Adds simple workflows for zeta diversity, species contributions, composition partitioning, LCZD, local retention and environmental modelling.
* Fits, cross-validates and computes predictor importance with the validated model engines and site-group samplers. Species-informed sampling weights are applied automatically.
* Adds editable ggplot figures and six tutorials using the same openly licensed Amazonian stream-fish dataset. Mathematical foundations, sampling and model fitting have separate technical articles.

* Continues the earlier zetaGDUM package under the name `multisite`.
* Documents exact incidence and abundance zeta, species contributions, relative-abundance dissimilarity, LCZD, local retention and additive MS-GDUM.
* Includes the matched spread-only comparator, coherent component prediction and held-out predictive attribution.
* Keeps exploratory likelihood, covariance, bootstrap and Bayesian inference out of the public interface. The API review records the disposition of all former exports.
* Rejects incompatible distances and invalid site indices before calling native matrix routines.
* Adds six tutorials, a methodological reference index, cross-platform checks and a GitHub Pages build.
