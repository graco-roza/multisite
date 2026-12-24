# A fixed synthetic table exercises the validated calculations without simulation.
frozen_results <- function(pkg) {
  api <- asNamespace(pkg)
  frozen <- pkg == "zetaGDUM"
  fit_api <- function(suffix) api[[paste0(if (frozen) "ugdm_" else "msgdum_", suffix)]]
  diversity_api <- function(legacy, current) api[[if (frozen) legacy else current]]
  i <- seq_len(24)
  env <- data.frame(pH = 5 + i / 10, depth = 1 + (7L * i) %% 19L)
  x <- cbind(diatom = 1 + i %% 7, green = pmax(i %% 6 - 1, 0),
             flagellate = pmax(3 - i %% 8, 0), cyanobacterium = (3 * i) %% 11)
  sets <- api$sample_sets(nrow(x), 3, 160, seed = 41)
  base <- fit_api("design")(env, sets, dist_matrix = diversity_api("coords_dist", "site_distances")(cbind(i, i %% 5)))
  counts <- fit_api("response")(x, sets, "relative")
  pos <- fit_api("position_design")(base, env, "nonlinear")
  fit <- fit_api("fit_position")(pos, counts$y, counts$trials, ridge = .002)
  spread <- fit_api("fit_position")(pos, counts$y, counts$trials, ridge = .002,
                                 spread_only = TRUE)
  response <- fit_api("component_response")(x, sets)
  # The frozen component design has nonlinear position only.
  design <- do.call(fit_api("component_design"),
                    c(list(env, sets), if (!frozen) list(position = "nonlinear")))
  # The frozen results used this penalty. Package defaults are unpenalised.
  coherent <- fit_api("fit_components")(design, response, ridge = .001)
  independent <- fit_api("fit_components")(design, response, "independent", ridge = .001)
  early <- api$zeta_order_information(x, env, order = 2:4)
  list(
    incidence = diversity_api("zeta_curve", ".zeta_curve")(x, 6, "presence"),
    abundance = diversity_api("zeta_curve", ".zeta_curve")(x, 6, "abundance"),
    species = diversity_api("expected_species_contributions", ".zeta_species_expected")(x, 3, "relative"),
    retention = diversity_api("zeta_local_retention", ".local_retention")(x, "relative", max_order = 6),
    lczd = diversity_api("zeta_lczd", ".lczd")(x, 2:4),
    order = early[c("mean_zeta", "sharing_probability", "response_variance",
                    "position_variance", "spread_variance", "design_rank")],
    sets = sets,
    components = unclass(response),
    fit = fit[c("coef", "D2", "converged")],
    prediction = fit_api("predict")(fit, pos),
    spread_only = fit_api("predict")(spread, pos),
    coherent = fit_api("predict_components")(coherent, design),
    independent = fit_api("predict_components")(independent, design),
    attribution = fit_api("within_order_importance")(fit, pos, counts$y, counts$trials)$hierarchy
  )
}
