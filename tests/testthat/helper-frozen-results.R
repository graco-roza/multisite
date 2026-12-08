# A fixed synthetic table exercises the validated calculations without simulation.
frozen_results <- function(pkg) {
  api <- asNamespace(pkg)
  i <- seq_len(24)
  env <- data.frame(pH = 5 + i / 10, depth = 1 + (7L * i) %% 19L)
  x <- cbind(diatom = 1 + i %% 7, green = pmax(i %% 6 - 1, 0),
             flagellate = pmax(3 - i %% 8, 0), cyanobacterium = (3 * i) %% 11)
  sets <- api$sample_sets(nrow(x), 3, 160, seed = 41)
  base <- api$ugdm_design(env, sets, dist_matrix = api$coords_dist(cbind(i, i %% 5)))
  counts <- api$ugdm_response(x, sets, "relative")
  pos <- api$ugdm_position_design(base, env, "nonlinear")
  fit <- api$ugdm_fit_position(pos, counts$y, counts$trials, ridge = .002)
  spread <- api$ugdm_fit_position(pos, counts$y, counts$trials, ridge = .002,
                                 spread_only = TRUE)
  response <- api$ugdm_component_response(x, sets)
  design <- api$ugdm_component_design(env, sets)
  coherent <- api$ugdm_fit_components(design, response)
  independent <- api$ugdm_fit_components(design, response, "independent")
  early <- api$zeta_order_information(x, env, orders = 2:4)
  list(
    incidence = api$zeta_curve(x, 6, "presence"),
    abundance = api$zeta_curve(x, 6, "abundance"),
    species = api$expected_species_contributions(x, 3, "relative"),
    retention = api$zeta_local_retention(x, "relative", max_order = 6),
    lczd = api$zeta_lczd(x, 2:4),
    order = early[c("mean_zeta", "sharing_probability", "response_variance",
                    "position_variance", "spread_variance", "design_rank")],
    sets = sets,
    components = unclass(response),
    fit = fit[c("coef", "D2", "converged")],
    prediction = api$ugdm_predict(fit, pos),
    spread_only = api$ugdm_predict(spread, pos),
    coherent = api$ugdm_predict_components(coherent, design),
    independent = api$ugdm_predict_components(independent, design),
    attribution = api$ugdm_within_order_importance(fit, pos, counts$y, counts$trials)$hierarchy
  )
}
