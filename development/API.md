# Public interface review

Baseline `principal/additive-msgdum` at `1ddbdb8`. Every former export and registered S3 method is accounted for below.

The public functions retain their names and signatures. Compatibility tools are documented under their corresponding family. Private functions remain covered by the inherited test suite. Experimental inference remains available for development through the preserved branch history.

## Multisite diversity

`zeta_decompose()`, `zeta_curve()`, `zeta_weights()`, `species_contributions()`, `expected_species_contributions()`, `dominance_matrix()`, `rarity_species_pool()`, `zeta_break()`.

## Compositional decomposition

`ugdm_component_response()`, `zeta_sets()`, `pair_partition()`.

## Local distinctiveness

`zeta_lczd()`, `zeta_local_retention()`, `conditional_zeta()`, `conditional_zeta_dissimilarity()`.

## Environmental modelling

`ugdm_response()`, `ugdm_design()`, `ugdm_fit()`, `ugdm_position_design()`, `ugdm_fit_position()`, `ugdm_predict()`, `ugdm_position_contrast()`, `ugdm_within_order_importance()`, `ugdm_component_design()`, `ugdm_fit_components()`, `ugdm_predict_components()`, `ugdm_component_importance()`.

## Sampling and diagnostics

`sample_sets()`, `sample_sets_balanced()`, `sample_sets_stratified()`, `coords_dist()`, `zeta_order_information()`, `plot.zeta_order_information()`, `ugdm_component_support()`, `ugdm_component_surface()`, `ugdm_validate()`, `ugdm_validate_components()`, `ugdm_site_partitions()`, `ugdm_select_penalties()`, `ugdm_position_diagnostics()`, `ugdm_component_diagnostics()`, `sample_sets_species()`, `sample_sets_weighted()`, `set_weights()`, `site_weights()`, `simulate_metacommunity()`.

## Compatibility tools

`dominance_matrix()`, `rarity_species_pool()`, `zeta_break()`, `sample_sets_species()`, `sample_sets_weighted()`, `set_weights()`, `site_weights()`, `simulate_metacommunity()`.

## Internal utilities and historical workflows

`compare_orders()`, `sample_sets_conditioned()`, `sample_sets_coupled()`, `sample_sets_matched()`, `ugdm_configuration_effects()`, `ugdm_crossproducts()`, `ugdm_curvature_penalty()`, `ugdm_fit_analytical()`, `ugdm_fit_variant()`, `ugdm_local_distinctiveness()`, `ugdm_model_design()`, `ugdm_order_limits()`, `ugdm_order_status()`, `ugdm_path_data()`, `ugdm_sampling_pilot()`, `ugdm_shapley()`, `ugdm_variant_diagnostics()`, `ugdm_assess_components()`, `zeta_order_precision()`, `zeta_order_support()`, `zeta_orders()`, `zeta_temporal_retention()`.

## Experimental inference

`u_matched_covariance()`, `u_overlap_covariance()`, `ugdm_bayes_gmm()`, `ugdm_conditioned_score_plan()`, `ugdm_conditioned_scores()`, `ugdm_contrast_budget()`, `ugdm_empirical_likelihood()`, `ugdm_global_score_plan()`, `ugdm_global_site_scores()`, `ugdm_gmm_tangent()`, `ugdm_importance()`, `ugdm_jel()`, `ugdm_jel_refined()`, `ugdm_pair_covariance()`, `ugdm_pool_scores()`, `ugdm_pseudovalue_bootstrap()`, `ugdm_pseudovalue_noise()`, `ugdm_score_covariance()`, `ugdm_score_pseudovalues()`, `ugdm_site_uncertainty()`, `ugdm_within_order_diagnostic()`, `ugdm_within_order_resample()`.

## Registered display methods

`plot.zeta_order_information()`, `print.ugdm_fit()`, `print.zeta_orders()`.

Private inferential functions include covariance and score estimators, empirical likelihood, posterior and bootstrap routines, and inferential within-order diagnostics. Use the public held-out predictive metrics and descriptive attribution for the manuscript workflows.
