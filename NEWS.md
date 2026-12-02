# zetaGDUM (development)

* `ugdm_plot_components()` draws the effects of a component MS-GDUM: spread as GDM-style partial-ecological-distance (I-spline) curves and position as a forest plot, side by side or one at a time (`which`), for all or selected predictors. `ugdm_component_effects()` returns the underlying tidy data.
* `ugdm_fit_components()` gains `bootstrap`, `wsite`, `seed` and `cores`: a Bayesian bootstrap over sites (Dirichlet weights on sites, a set weighted by the product of its sites' weights) kept in `fit$draws` and used by `summary()`, `ugdm_component_effects()` and `ugdm_plot_components()`.
* `ugdm_component_design()` derives `easting` and `northing` predictors from `coordinates` by default (`coordinate_position = TRUE`), so directional (for example latitudinal) gradients get their own spread and position effects instead of being absorbed by the isotropic geographic-distance curve; `coordinate_position = FALSE` keeps distance only. Longitude/latitude are projected to kilometres about the training centre, and evaluation designs reuse the reference's choice and projection.
* `print()` and `summary()` methods for component fits.
* Examples for the component functions and a `components` vignette.
* `set_weights()` is vectorised (identical results).

* Explicit spread-by-position interactions are withdrawn from the public interface. The experimental implementation (design, fitting, diagnostics, contrasts, penalty selection with interaction shrinkage, contextual spread, and the `interaction` component model) is preserved unchanged on the `experimental/interactions` branch.
* The additive position models keep their numerical behaviour under new names: `ugdm_position_design()` (was `ugdm_interaction_design(spread = "constant")`), `ugdm_fit_position()` (was `ugdm_fit_interactions()` without interaction shrinkage), `ugdm_position_contrast()`, `ugdm_position_diagnostics()` (spread and position deviance allocations only) and `ugdm_select_penalties()`.
* `ugdm_component_design()` and `ugdm_validate_components()` accept `spread_only` and `additive` models only; `ugdm_fit_components()` no longer has `interaction_shrink`; `ugdm_component_diagnostics()` no longer returns interaction residuals.
* `ugdm_site_partitions()` is retained (moved to `validate.R`).
