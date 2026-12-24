# Model-specific precision planning with msgdum_information(). It is separate from
# the default sampling plan and is kept for the MS-GDUM calibration scripts.
.zeta_order_information_plan <- function(ecological, community, environment, coordinates,
    orders, response, geographic, lonlat, pilot_sets, support, tolerance,
    level, safety, error, memory_gib) {
  n <- nrow(community)
  upper <- min(n - 1L, max(colSums(community > 0)))
  env <- as.data.frame(environment)
  type <- if (response == "relative") "abundance" else "incidence"
  seeds <- sample.int(.Machine$integer.max, length(orders))
  diagnostics <- stats::setNames(vector("list", length(orders)), as.character(orders))
  results <- vector("list", length(orders))
  for (j in seq_along(orders)) {
    k <- orders[j]
    row <- ecological[ecological$order == k, , drop = FALSE]
    possible <- round(choose(n, k))
    structural_zero <- (is.finite(row$response_variance) && row$response_variance == 0 &&
      row$variance_method != "sampled") || k > upper || possible <= 1
    composition_ok <- isTRUE(is.finite(row$response_variance) && is.finite(row$variance_se) &&
      row$response_variance > 2 * row$variance_se && row$sharing_probability > 0 && possible > 1)
    result <- data.frame(order = k, possible = possible,
      compositional_information = if (structural_zero) FALSE else if (composition_ok) TRUE else NA,
      environmental_information = NA, required_sets = NA_real_, random_forecast = NA_real_,
      exact = FALSE, condition_number = NA_real_, pilot_agreement = NA_real_,
      index_limit = floor(.Machine$integer.max / k), index_feasible = NA,
      minimum_memory_gib = NA_real_, design_storage = NA_character_, memory_feasible = NA,
      feasible = FALSE,
      status = "unresolved", reason = NA_character_)
    if (structural_zero) {
      result$status <- "insufficient_composition"
      result$reason <- "No compositional variation."
    } else if (!composition_ok) {
      result$status <- "unresolved_composition"
      result$reason <- "Compositional variation not resolved by pilot."
    } else if (isTRUE(row$unsupported_predictors > 0)) {
      result$environmental_information <- FALSE
      result$status <- "unsupported_basis"
      result$reason <- "Predictors do not support current spline basis."
    } else {
      info <- tryCatch(msgdum_information(community, env, order = k, type = type,
        coordinates = if (geographic) coordinates else NULL,
        lonlat = lonlat, geographic = geographic, pilot_sets = pilot_sets, tolerance = tolerance, level = level, safety = safety,
        exact_limit = min(pilot_sets, result$index_limit), seed = seeds[j],
        method = "gaussian", target = "supported", support = support, error = error),
        error = function(e) e)
      if (inherits(info, "error")) {
        result$status <- "unresolved_diagnostic"
        result$reason <- conditionMessage(info)
      } else {
        diagnostics[[j]] <- info
        s <- summary(info)
        result$condition_number <- s$condition_number
        result$pilot_agreement <- s$pilot_agreement
        result$random_forecast <- s$extrapolated_sets
        valid <- isTRUE(s$status %in% c("exact", "extrapolated") &&
          is.finite(s$recommended_sets) && s$recommended_sets > 0)
        if (!valid) {
          result$status <- s$status
          result$reason <- if (!is.na(s$detail)) s$detail else "Environmental precision unresolved."
        } else {
          result$environmental_information <- TRUE
          required <- min(s$recommended_sets, possible)
          result$required_sets <- required
          result$exact <- is.finite(possible) && required == possible
          f <- .msgdum_feasibility(k, required, ncol(env), n, geographic, memory_gib)
          result$index_feasible <- f$index_feasible
          result$minimum_memory_gib <- f$minimum_memory_gib
          result$design_storage <- f$design_storage
          result$memory_feasible <- f$memory_feasible
          result$feasible <- f$feasible
          result$status <- if (!f$index_feasible) "computationally_infeasible" else
            if (!f$memory_feasible) "memory_budget_exceeded" else "feasible"
          result$reason <- switch(result$status,
            computationally_infeasible = "Native combination matrix limit exceeded.",
            memory_budget_exceeded = "Minimum storage exceeds memory budget.",
            feasible = if (result$exact) "Complete enumeration recommended." else "Supported-gradient precision forecast available.")
        }
      }
    }
    results[[j]] <- result
  }
  planning <- do.call(rbind, results)
  rownames(planning) <- NULL
  highest <- function(x) if (length(x)) max(x) else NA_integer_
  feasible <- planning$order[planning$feasible %in% TRUE]
  out <- ecological
  for (column in setdiff(names(planning), names(out)))
    out[[column]] <- planning[[column]][match(out$order, planning$order)]
  attr(out, "max_compositional_order") <- highest(planning$order[planning$compositional_information %in% TRUE])
  attr(out, "max_environmental_order") <- highest(planning$order[planning$environmental_information %in% TRUE])
  attr(out, "max_feasible_order") <- highest(feasible)
  attr(out, "feasible_orders") <- feasible
  attr(out, "recommended_orders") <- intersect(unique(c(2L, 3L, highest(feasible))), feasible)
  attr(out, "planning") <- planning
  attr(out, "information_diagnostics") <- diagnostics
  attr(out, "precision_settings") <- list(position = "linear", ridge = 0,
    target = "supported", method = "gaussian", support = support, tolerance = tolerance,
    level = level, safety = safety, error = error, memory_gib = memory_gib, calibrated = FALSE)
  out
}
