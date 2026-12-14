# Run from the repository root with multisite installed. Uses simulations only.
library(multisite)
root <- "docs/adaptive-sampling/information-budget"
out <- file.path(root, "larger-communities")
source(file.path(root, "simulate.R"))
ms <- asNamespace("multisite")

cases <- data.frame(sites = rep(c(140L, 180L), each = 2L), seed = 810201:810204)
order <- 3L
tolerance <- .05
reference_tolerance <- .005
repetitions <- 5L
resource_limit <- 262144L
random_groups <- function(n, m, seed) {
  withr::with_seed(seed, ms$uniform_model_sets_cpp(n, order, as.integer(m)))
}

validate_case <- function(n, seed) {
  sim <- simulate_information_community("A", seed, n_sites = n)
  x <- sim$community
  env <- sim$environment
  total <- choose(n, order)
  initial <- matrix(seq_len(order), nrow = 1L)
  base <- msgdum_design(env, initial)
  template <- msgdum_position_design(base, env, "linear")
  design <- ms$.gdum_compact_design(template, base, env, NULL, initial)
  contrasts <- ms$.information_contrasts(template, 101L)
  response <- function(idx) {
    y <- ms$.gdum_group_response(x, idx, "relative")
    stopifnot(all(y$keep), all(y$trials == 1))
    y$y
  }
  fit <- function(idx, y, start = NULL) {
    local_design <- design
    local_design$idx <- idx
    warnings <- character()
    elapsed <- system.time(value <- tryCatch(withCallingHandlers({
      engine <- ms$.gdum_stream_fit(local_design, y, trials = NULL, sampling_weights = NULL,
                                   ridge = 0, start = start, assessment = FALSE)
      stopifnot(all(engine$strengths == 0))
      effect <- drop(contrasts$matrix %*% engine$coef)
      status <- if (!all(is.finite(effect))) "nonfinite" else if (isTRUE(engine$constant)) {
        "constant"
      } else if (isTRUE(engine$converged)) "converged" else "nonconverged"
      list(engine = engine, effect = effect, status = status, error = "")
    }, warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = function(e) {
      list(engine = NULL, effect = NULL, status = "error", error = conditionMessage(e))
    }))[["elapsed"]]
    c(value, list(seconds = unname(elapsed), warnings = paste(warnings, collapse = " | ")))
  }

  # Confirm numerical stability of the exact population optimum before trying
  # random budgets. Use the same exact groups with distinct initial values.
  ref_started <- proc.time()[["elapsed"]]
  exact_idx <- ms$coverage_enumerate_cpp(n, order, total)
  exact_y <- response(exact_idx)
  zero <- fit(exact_idx, exact_y)
  warm_idx <- random_groups(n, 20000L, seed + 1000L)
  warm <- fit(warm_idx, response(warm_idx))
  check <- fit(exact_idx, exact_y, start = warm$engine)
  both <- zero$status == "converged" && check$status == "converged" && warm$status == "converged"
  disagreement <- if (both) max(abs(zero$effect - check$effect)) else NA_real_
  stable <- both && disagreement <= reference_tolerance
  reference <- data.frame(seed, sites = n, order, possible = total, stable,
    cold_status = zero$status, warm_status = check$status, initializer_status = warm$status,
    max_effect_difference = disagreement,
    cold_gradient = if (!is.null(zero$engine)) zero$engine$projected_gradient else NA_real_,
    warm_gradient = if (!is.null(check$engine)) check$engine$projected_gradient else NA_real_,
    reference_seconds = unname(proc.time()[["elapsed"]] - ref_started),
    warnings = paste(zero$warnings, warm$warnings, check$warnings, sep = " | "))
  if (!stable) return(list(reference = reference))

  plan <- msgdum_information(x, env, order = order, pilot_sets = 4096L, tolerance = tolerance,
                             level = .95, safety = .5, exact_limit = 0, seed = 123L)
  stopifnot(plan$summary$model_fits == 0L)
  budget <- plan$summary$recommended_sets
  analysis_status <- if (!is.finite(budget)) "diagnostic_unresolved" else if (budget >= total) {
    "exact_preferred"
  } else if (budget > resource_limit) "resource_limit" else "tested_random"
  plan_table <- cbind(seed, sites = n, analysis_status, plan$summary)
  if (analysis_status != "tested_random") return(list(reference = reference, plan = plan_table))

  target <- (zero$effect + check$effect) / 2
  rows <- lapply(seq_len(repetitions), function(j) {
    idx <- random_groups(n, budget, seed + 2000L + j)
    result <- fit(idx, response(idx))
    error <- if (!is.null(result$effect)) abs(result$effect - target)
    data.frame(seed, sites = n, order, budget, repetition = j,
               status = result$status, passed = result$status == "converged" && max(error) <= tolerance,
               max_error = if (length(error)) max(error) else NA_real_,
               max_position_error = if (length(error)) max(error[contrasts$grid$effect == "position"]) else NA_real_,
               max_spread_error = if (length(error)) max(error[contrasts$grid$effect == "spread"]) else NA_real_,
               fit_seconds = result$seconds, warnings = result$warnings, error = result$error)
  })
  list(reference = reference, plan = plan_table, fits = do.call(rbind, rows))
}

results <- lapply(seq_len(nrow(cases)), function(i) {
  result <- validate_case(cases$sites[i], cases$seed[i])
  message("Seed ", cases$seed[i], ", n = ", cases$sites[i], ": reference ",
          if (result$reference$stable) "stable" else "unresolved", ", ",
          if (is.null(result$plan)) "no forecast tested" else result$plan$analysis_status)
  result
})
for (name in c("reference", "plan", "fits")) {
  tab <- do.call(rbind, lapply(results, `[[`, name))
  if (!is.null(tab)) utils::write.csv(tab, file.path(out, paste0(name, ".csv")), row.names = FALSE)
}
