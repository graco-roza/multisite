#' Plan and fit a practical starting MS-GDUM
#'
#' Compare uniform and importance-weighted species-informed sampling at a few
#' fixed draw counts. Estimate the cost of the requested coverage and,
#' optionally, fit a model to a fresh sample at a practical starting budget.
#'
#' @inheritParams msgdum
#' @param budgets Increasing draw counts to evaluate per strategy. The default
#'   is 3000 and 12000. The largest count sets the effort for this starting
#'   analysis. It does not limit the extrapolated coverage estimate.
#' @param strategies Candidate sampling designs, `"random"` and/or `"species"`.
#' @param forecast_sets Draws in a separate, geometry-only uniform pilot
#'   (default 250000). Use zero to skip it. The pilot measures coverage at half
#'   and all of this budget and does not increase the starting model budget.
#' @param target Target coverage for the environmental, response and joint
#'   spaces (default 0.80).
#' @param tolerance Geometric tolerance in standardised units (default 0.25).
#' @param distribution_tolerance Maximum marginal and projected distribution
#'   discrepancy (default 0.10).
#' @param reference_sets Size of each of the independent reference and audit
#'   samples (default 1500). Both use the complete population when it fits.
#' @param min_ess_fraction Minimum importance-weighted effective sample size
#'   fraction for automatic species-informed selection (default 0.40).
#' @param fit Fit [msgdum()] at the selected budget (default `TRUE`). With
#'   `FALSE`, return the same plan and audit without fitting a model.
#' @return A list with `plan` (including `sampling`, `n_sets` and `seed`
#'   for reproducing the fit and `estimated_uniform_sets` for reaching all three
#'   geometric targets under uniform sampling), `pilot` checkpoints,
#'   `uniform_geometry` checkpoints, `estimates` by coverage metric,
#'   `audit`, `reference_diagnostics`, and `model`.
#'   `model` is a regular `msgdum` object when requested.
#' @details
#' If the full combination population fits within the largest starting budget,
#' it is enumerated. Otherwise, each strategy uses a nested path of independent
#' combination draws. The smallest checkpoint meeting the geometric,
#' distribution, site participation and weight requirements is selected.
#' If there is no such checkpoint, the largest starting budget is used.
#' When comparing strategies at that budget, species-informed sampling is
#' preferred if it meets the distribution and weight requirements and either
#' improves the weakest geometric coverage by at least one percentage point
#' or doubles sharing on a reference with at most 10% sharing while remaining
#' within one percentage point of uniform coverage. This is a practical
#' rule for choosing a starting sample.
#'
#' Coverage uses the configuration spaces in [msgdum_sampling()]. The
#' optimistic estimate assumes equal per-reference hit rates. The extrapolated
#' estimate uses the last two observed checkpoints and allows the average hit
#' rate to decline as easy-to-reach configurations are covered. Flat or zero
#' checkpoints may leave the estimate unavailable. Extrapolation requires at
#' least 20 covered reference rows at both checkpoints. Estimates are projections
#' for geometric coverage. The independent audit reports the criteria actually
#' attained at the selected budget. It may fail, and the starting fit can still
#' be used for exploration. Use [msgdum_budget()] to investigate numerical
#' precision of fitted effects.
#' @examples
#' sim <- simulate_metacommunity(35, 40, seed = 12)
#' start <- msgdum_start(sim$community, sim$environment, order = 3, seed = 12)
#' start$plan
#' start$audit
#' summary(start$model)
#' @seealso [msgdum_sampling()], [msgdum_budget()]
#' @export
msgdum_start <- function(community, environment, order = 2L,
                         type = c("abundance", "incidence"), coordinates = NULL,
                         lonlat = FALSE, geographic = FALSE,
                         budgets = c(3000L, 12000L), strategies = c("random", "species"),
                         forecast_sets = 250000L, target = .80, tolerance = .25, distribution_tolerance = .10,
                         reference_sets = 1500L, min_ess_fraction = .40,
                         position = c("linear", "nonlinear"), ridge = 0,
                         fit = TRUE, seed = NULL) {
  type <- match.arg(type)
  position <- match.arg(position)
  strategies <- match.arg(strategies, c("random", "species"), several.ok = TRUE)
  .coverage_flag(fit, "fit")
  .coverage_flag(lonlat, "lonlat")
  .coverage_flag(geographic, "geographic")
  if (!length(budgets) || is.unsorted(budgets, strictly = TRUE)) {
    stop("Supply increasing starting budgets.", call. = FALSE)
  }
  budgets <- vapply(budgets, .set_design_integer, integer(1L), name = "budgets")
  .coverage_fraction(target, "target")
  .coverage_fraction(distribution_tolerance, "distribution_tolerance")
  .coverage_fraction(min_ess_fraction, "min_ess_fraction")
  forecast_sets <- .set_design_integer(forecast_sets, "forecast_sets", minimum = 0L)
  options <- .coverage_controls(coverage = target, tolerance = tolerance,
                                reference_sets = reference_sets, audit_sets = reference_sets)
  options$response_coverage <- options$joint_coverage <- target
  options$distribution_tolerance <- distribution_tolerance
  x <- .msgdum_input(community, environment, coordinates, lonlat, geographic,
                     order, "random", max(budgets), NULL, ridge)
  inputs <- list(community = x$community, environment = as.matrix(x$environment),
                 presence = (x$community > 0) * 1L,
                 component = if (type == "abundance") "relative" else "total",
                 distance = if (geographic) site_distances(x$coordinates, lonlat))
  options$possible <- round(choose(nrow(x$community), x$order))
  exact <- options$possible <= max(budgets)
  .coverage_check_size(if (exact) options$possible else max(budgets), x$order)

  seeds <- if (is.null(seed)) sample.int(.Machine$integer.max, 7L) else
    withr::with_seed(seed, sample.int(.Machine$integer.max, 7L))
  space <- .joint_reference(inputs, x$order, options, seeds[1:3])
  if (exact) {
    strategies <- "exact"
    budgets <- options$possible
  }
  pilot <- do.call(rbind, lapply(unique(strategies), function(strategy) {
    sets <- withr::with_seed(seeds[if (strategy == "species") 5L else 4L],
                            .msgdum_sets(x$community, x$order, strategy, max(budgets)))
    cbind(sampling = strategy,
          .start_checkpoints(sets, budgets, inputs, space, space$target, options))
  }))
  draws <- .start_select(pilot, space$diagnostics, options, min_ess_fraction)
  plan <- data.frame(order = x$order, sampling = draws$sampling, n_sets = draws$draws,
                     seed = seeds[6L], target = target, exact = exact,
                     pilot_passed = draws$passed && space$diagnostics$sufficient_precision)
  geometry <- if (!exact && forecast_sets > 0) {
    withr::with_seed(seeds[7L], .start_geometry(inputs, x$order, forecast_sets, space, options))
  } else {
    pilot[pilot$sampling %in% c("random", "exact"), ]
  }
  estimates <- if (nrow(geometry)) {
    .start_estimates(geometry, target, space$diagnostics$reference_sets)
  } else NULL
  plan$estimated_uniform_sets <- if (!is.null(estimates)) max(estimates$estimated_sets) else NA_real_
  plan$optimistic_uniform_sets <- if (!is.null(estimates)) max(estimates$optimistic_sets) else NA_real_

  model <- NULL
  if (fit) {
    model <- msgdum(x$community, x$environment, order = x$order, type = type,
                    coordinates = x$coordinates, lonlat = lonlat, geographic = geographic,
                    sampling = plan$sampling, n_sets = plan$n_sets, seed = plan$seed,
                    position = position, ridge = ridge)
    sets <- list(idx = model$training$design$idx, weights = model$training$weights)
  } else {
    sets <- withr::with_seed(plan$seed,
                            .msgdum_sets(x$community, x$order, plan$sampling, plan$n_sets))
  }
  audit <- .start_checkpoints(sets, plan$n_sets, inputs, space, space$audit, options)
  audit$passed <- audit$passed && space$diagnostics$sufficient_precision
  list(plan = plan, pilot = pilot, uniform_geometry = geometry, estimates = estimates, audit = audit,
       reference_diagnostics = space$diagnostics, model = model)
}

.start_checkpoints <- function(sets, budgets, inputs, space, target, options) {
  state <- .joint_state(target)
  indices <- lapply(target$config[1:3], .coverage_binary_index)
  visited <- rep(FALSE, nrow(inputs$community))
  previous <- valid <- 0L
  checkpoints <- vector("list", length(budgets))
  for (j in seq_along(budgets)) {
    budget <- budgets[j]
    for (first in seq.int(previous + 1L, budget, by = 10000L)) {
      rows <- seq.int(first, min(budget, first + 9999L))
      idx <- sets$idx[rows, , drop = FALSE]
      batch <- .joint_raw(idx, inputs)
      visited[idx[batch$keep, , drop = FALSE]] <- TRUE
      valid <- valid + sum(batch$keep)
      state <- .joint_update(state, batch, sets$weights[rows][batch$keep],
                              target, space$scales, space$directions, options$tolerance, indices)
    }
    previous <- budget
    metrics <- .joint_metrics(state, target, budget, valid, visited, NA_real_)$row
    metrics$passed <- .joint_pass(metrics, options)
    checkpoints[[j]] <- metrics
  }
  do.call(rbind, checkpoints)
}

.start_select <- function(pilot, reference, options, min_ess_fraction) {
  eligible <- with(pilot, sampling != "species" | ess_fraction >= min_ess_fraction)
  passed <- eligible & pilot$passed & reference$sufficient_precision
  if (any(passed)) {
    rows <- pilot[passed, ]
    return(rows[order(rows$draws, -rows$effective_sample_size), ][1L, ])
  }

  last <- pilot[pilot$draws == max(pilot$draws), ]
  random <- last[last$sampling == "random", ]
  species <- last[last$sampling == "species", ]
  if (!nrow(random) || !nrow(species)) return(last[1L, ])

  geometry <- function(d) min(d$environmental_coverage, d$joint_coverage, d$response_coverage)
  eligible <- reference$sufficient_precision && species$ess_fraction >= min_ess_fraction &&
    max(species$marginal_distance, species$projected_distance) <= options$distribution_tolerance &&
    species$site_coverage >= random$site_coverage
  gain <- geometry(species) - geometry(random)
  sharing <- reference$reference_shared_fraction <= .10 &&
    species$shared_fraction > 2 * random$shared_fraction
  if (eligible && (gain >= .01 || (gain >= -.01 && sharing))) species else random
}

.start_geometry <- function(inputs, order, forecast_sets, space, options) {
  n <- nrow(inputs$community)
  exact <- options$possible <= forecast_sets
  checkpoints <- if (exact) options$possible else unique(c(ceiling(forecast_sets / 2), forecast_sets))
  if (exact) {
    .coverage_check_size(checkpoints, order)
    sets <- coverage_enumerate_cpp(n, order, checkpoints)
  }
  target <- space$target$config[1:3]
  indices <- lapply(target, .coverage_binary_index)
  cutoff <- c(environmental = options$tolerance, response = options$tolerance,
              joint = options$tolerance / sqrt(ncol(target$joint)))
  previous <- 0L
  batch_size <- max(1L, min(20000L, 1000000L %/% order))
  result <- vector("list", length(checkpoints))
  for (j in seq_along(checkpoints)) {
    budget <- checkpoints[j]
    for (first in seq.int(previous + 1L, budget, by = batch_size)) {
      last <- min(budget, first + batch_size - 1L)
      idx <- if (exact) {
        sets[first:last, , drop = FALSE]
      } else if (order <= 32L) {
        uniform_model_sets_cpp(n, order, last - first + 1L)
      } else {
        sample_sets(n, order, last - first + 1L)
      }
      response <- .gdum_group_response(inputs$community, idx, inputs$component)
      raw <- cbind(.coverage_space(inputs$environment, idx, inputs$distance, c(0, 1))[
        response$keep, , drop = FALSE], dissimilarity = response$y[response$keep])
      config <- .joint_config(raw, space$scales)
      coverage <- vapply(names(indices), function(metric) {
        mean(.coverage_binary_index_update(indices[[metric]], config[[metric]], cutoff[[metric]]))
      }, numeric(1L))
    }
    result[[j]] <- data.frame(
      sampling = if (exact) "exact" else "random", draws = budget,
      environmental_coverage = coverage[["environmental"]],
      response_coverage = coverage[["response"]],
      joint_coverage = coverage[["joint"]]
    )
    previous <- budget
  }
  do.call(rbind, result)
}

.start_estimates <- function(pilot, target, reference_sets) {
  metrics <- c("environmental_coverage", "response_coverage", "joint_coverage")
  do.call(rbind, lapply(metrics, function(metric) {
    covered <- pilot[[metric]]
    reached <- covered >= target
    optimistic <- estimate <- NA_real_
    if (any(reached)) {
      optimistic <- estimate <- min(pilot$draws[reached])
    } else if (target < 1 && utils::tail(covered, 1L) > 0) {
      odds <- -log1p(-utils::tail(covered, 2L))
      m <- utils::tail(pilot$draws, 2L)
      needed <- -log1p(-target) / utils::tail(odds, 1L)
      optimistic <- ceiling(utils::tail(m, 1L) * needed)
      if (length(m) == 2L && odds[1L] < odds[2L] &&
          utils::tail(covered, 2L)[1L] * reference_sets >= 20) {
        rate <- min(1, diff(log(odds)) / diff(log(m)))
        prediction <- utils::tail(m, 1L) * needed^(1 / rate)
        if (is.finite(prediction) && prediction < 2^53) estimate <- ceiling(prediction)
      }
    }
    data.frame(sampling = pilot$sampling[1L], metric = metric,
               optimistic_sets = optimistic, estimated_sets = estimate,
               reached_in_pilot = any(reached))
  }))
}
