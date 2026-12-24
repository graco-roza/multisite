#' Fit a multisite model of environmental associations
#'
#' Model how differences in community composition relate to environmental
#' position (where sites sit along a gradient) and environmental spread
#' (how far apart they are on that gradient). An order of two uses site
#' pairs. Larger orders use groups of more than two sites.
#'
#' @param community A numeric site-by-taxon table of nonnegative abundances.
#'   Each site needs at least one recorded taxon.
#' @param environment A numeric data frame or matrix with predictors in columns
#'   and rows in the same site order as `community`.
#' @param order Number of distinct sites in a group, or a vector to fit one
#'   model per order. Defaults to two, or to the recommended orders when
#'   `sampling` is a result of [zeta_order_information()].
#' @param type `"abundance"` (default) uses relative-abundance dissimilarity.
#'   `"incidence"` uses one minus shared richness divided by mean richness.
#' @param coordinates Optional matrix or data frame with two coordinate columns
#'   in site order, for spatial cross-validation or a geographic distance term.
#' @param lonlat Whether coordinates are longitude and latitude in degrees.
#' @param geographic Include geographic distance as a predictor. Defaults to
#'   `FALSE`. Supply coordinates to enable it.
#' @param sampling Site-group sampler. `"random"` (default) draws uniform groups
#'   and enumerates all pairs when they fit the budget. `"balanced"` promotes
#'   even site representation. `"species"` oversamples groups sharing taxa
#'   and corrects for this using the sampler's weights. `"environmental"`
#'   uses the validated stratum-balanced sampler, improving coverage across a
#'   selected gradient while preserving the uniform marginal distribution.
#'   `"exact"` enumerates all groups and can require substantial memory.
#'   `"auto"` estimates a budget with [msgdum_sampling()] and fits using an
#'   independent uniform sample at the rounded-up mean of 30 selected budgets.
#'   A result of [zeta_order_information()] uses the combinations and weights
#'   of its sampling plan at `order`, and `n_sets` is then ignored.
#' @param n_sets Number of groups to sample (default 3000). Ignored for
#'   `sampling = "exact"`. For `"auto"`, this is the initial budget.
#' @param coverage Reference coverage target for `sampling = "auto"`.
#' @param sampling_control Optional named list of [msgdum_sampling()] controls
#'   for `"auto"`: `tolerance`, `site_coverage`, `max_sets`, `reference_sets`,
#'   `audit_sets`, `growth`, `stability`, `patience`, `exact_pairwise`,
#'   `repeats`, `interval`, `uncertainty_budgets` and `cores`. Use
#'   `list(repeats = 1L)` for a single adaptive path. Repetitions select a
#'   numerical budget for one fit and are separate from the Bayesian bootstrap.
#'   With the default `max_sets = Inf`, the search can exhaust the combination
#'   population. Supply a finite maximum only when a computational cap is needed.
#'   The fit retains the sampler status in `training$sampling_diagnostics` even
#'   when the budget cap or independent audit prevents convergence.
#' @param seed Optional random seed. Defaults to the current R random state.
#' @param strata Optional site-level stratum labels for environmental sampling.
#'   By default, use up to four quantile groups of the first predictor.
#' @param position How dissimilarity changes with the mean environment of a
#'   group. `"linear"` (default) fits one coefficient per predictor, a constant
#'   increase or decrease along the gradient. `"nonlinear"` fits a cubic curve,
#'   which allows humps, for example the highest dissimilarity at intermediate
#'   conditions.
#' @param ridge Optional nonnegative ridge penalty. Defaults to 0, which fits
#'   the model without a penalty.
#' @returns A fitted `msgdum` object. Use [summary()], [plot()],
#'   [msgdum_variance_partition()], [msgdum_bootstrap()] and [msgdum_cv()].
#'   The `engine` member stores the low-level fit for reproducibility. With
#'   several orders, a [msgdum_orders] list with one model per order.
#' @seealso [msgdum_position_design()], [msgdum_fit_position()]
#' @examples
#' data(epa_lakes)
#' nutrients <- log10(epa_lakes$environment[c("TP", "TN", "Chla")])
#' model <- msgdum(epa_lakes$community, nutrients, seed = 13)
#' summary(model)
#' plot(model)
#'
#' # From zeta diversity to models: plan the orders and combinations, then fit.
#' \donttest{
#' info <- zeta_order_information(epa_lakes$community, nutrients, seed = 13)
#' models <- msgdum(epa_lakes$community, nutrients, sampling = info, seed = 13)
#' plot(models)
#' }
#' @export
msgdum <- function(community, environment, order = 2L,
                   type = c("abundance", "incidence"), coordinates = NULL,
                   lonlat = FALSE, geographic = FALSE,
                   sampling = "random", n_sets = 3000L, seed = NULL, strata = NULL,
                   position = c("linear", "nonlinear"), ridge = 0,
                   coverage = .95, sampling_control = NULL) {
  if (missing(order)) order <- .default_orders(sampling)
  x <- .msgdum_input(community, environment, coordinates, lonlat, geographic,
                     order, sampling, n_sets, strata, ridge)
  x <- .msgdum_auto_settings(x, coverage, sampling_control)
  x$type <- match.arg(type)
  x$position <- match.arg(position)
  .msgdum_fit_orders(x, seed)
}

#' Model the components of relative-abundance dissimilarity
#'
#' The default coherent fit predicts total dissimilarity and the share
#' associated with abundance heterogeneity. Predicted occupancy-associated
#' dissimilarity and abundance heterogeneity add to the predicted total.
#' @inheritParams msgdum
#' @param architecture `"coherent"` (default) or `"independent"` component fits.
#' @param model Use environmental spread and position (`"additive"`, the
#'   default), or spread alone (`"spread_only"`).
#' @returns A fitted `msgdum` object. Its predictions contain shared
#'   composition, total dissimilarity, and the two dissimilarity components.
#'   With several orders, a [msgdum_orders] list with one model per order.
#' @seealso [msgdum_fit_components()], [zeta_partition()]
#' @examples
#' data(epa_lakes)
#' nutrients <- log10(epa_lakes$environment[c("TP", "TN", "Chla")])
#' summary(msgdum_components(epa_lakes$community, nutrients, seed = 13))
#' @export
msgdum_components <- function(community, environment, order = 2L, coordinates = NULL,
                              lonlat = FALSE, geographic = FALSE, sampling = "random",
                              n_sets = 3000L, seed = NULL, strata = NULL,
                              position = c("linear", "nonlinear"), ridge = 0,
                              architecture = c("coherent", "independent"),
                              model = c("additive", "spread_only"), coverage = .95,
                              sampling_control = NULL) {
  if (missing(order)) order <- .default_orders(sampling)
  x <- .msgdum_input(community, environment, coordinates, lonlat, geographic,
                     order, sampling, n_sets, strata, ridge)
  x <- .msgdum_auto_settings(x, coverage, sampling_control)
  x$type <- "abundance"
  x$architecture <- match.arg(architecture)
  x$model <- match.arg(model)
  x$position <- match.arg(position)
  .msgdum_fit_orders(x, seed)
}

.msgdum_sampling <- function(sampling) {
  if (inherits(sampling, c("zeta_order_information", "zeta_sampling_plan"))) return("plan")
  match.arg(sampling, c("random", "balanced", "species", "environmental", "exact", "auto"))
}

.msgdum_coordinates <- function(coordinates, n, lonlat = FALSE) {
  if (is.null(coordinates)) return(NULL)
  xy <- as.matrix(coordinates)
  if (!is.numeric(xy) || !identical(dim(xy), c(n, 2L)) || any(!is.finite(xy))) {
    stop("Supply two finite coordinate columns with one row per site.", call. = FALSE)
  }
  if (lonlat && (any(abs(xy[, 1L]) > 180) || any(abs(xy[, 2L]) > 90))) {
    stop("Supply longitude and latitude in decimal degrees, in that order.", call. = FALSE)
  }
  xy
}

.msgdum_input <- function(community, environment, coordinates, lonlat, geographic,
                          order, sampling, n_sets, strata, ridge) {
  if (anyNA(community)) stop("Supply complete community data.", call. = FALSE)
  community <- .conditional_community(community)
  n <- nrow(community)
  environment <- as.data.frame(environment)
  if (nrow(environment) != n || !ncol(environment) || anyDuplicated(names(environment)) ||
      !all(vapply(environment, function(z) is.numeric(z) && all(is.finite(z)), logical(1)))) {
    stop("Supply named, finite numeric predictors with one row per community site.", call. = FALSE)
  }
  coordinates <- .msgdum_coordinates(coordinates, n, lonlat)
  if (geographic && is.null(coordinates)) stop("Supply coordinates to model geographic distance.", call. = FALSE)
  if (!is.null(strata) && (length(strata) != n || anyNA(strata))) {
    stop("Supply one non-missing stratum label per site.", call. = FALSE)
  }
  if (any(rowSums(community) == 0)) stop("Every site must contain at least one taxon.", call. = FALSE)
  if (length(ridge) != 1L || !is.numeric(ridge) || !is.finite(ridge) || ridge < 0) {
    stop("Use a nonnegative ridge penalty.", call. = FALSE)
  }
  list(community = community, environment = environment, coordinates = coordinates,
       lonlat = lonlat, geographic = geographic, order = .zeta_orders(order, n),
       sampling = .msgdum_sampling(sampling), n_sets = .set_design_integer(n_sets, "n_sets"),
       strata = strata, ridge = ridge, plan = .msgdum_plan(sampling, community, order))
}

.msgdum_plan <- function(sampling, community, order) {
  if (is.character(sampling)) return(NULL)
  plan <- .zeta_plan(sampling)
  for (k in order) .plan_row(plan, k)
  if (nrow(community) != plan$n_sites || !identical(.rep_community_id(community), plan$community_id))
    stop("The sampling plan was made for a different community.", call. = FALSE)
  plan
}

.msgdum_sets <- function(x, k, sampling, n_sets, strata = NULL) {
  n <- nrow(x)
  if (sampling == "species") {
    sets <- sample_sets_species(x, k, n_sets = n_sets)
    return(list(idx = sets$idx, weights = sets$sampling_weights))
  }
  idx <- switch(sampling,
    random = sample_sets(n, k, n_sets = n_sets),
    balanced = sample_sets_balanced(n, k, n_sets = n_sets, design = "site"),
    environmental = sample_sets_balanced(n, k, n_sets = n_sets, design = "environment", strata = strata),
    exact = {
      if (lchoose(n, k) + log(k) > log(.Machine$integer.max)) {
        stop("There are too many groups to enumerate. Choose a sampling method.", call. = FALSE)
      }
      t(utils::combn(n, k))
    }
  )
  list(idx = idx, weights = rep(1, nrow(idx)))
}

.msgdum_auto_settings <- function(x, coverage, sampling_control) {
  valid <- c(setdiff(names(formals(.coverage_controls)), c("coverage", "min_sets")),
             "repeats", "interval", "uncertainty_budgets", "cores")
  if (!is.null(sampling_control) &&
      (!is.list(sampling_control) || anyDuplicated(names(sampling_control)) ||
       length(names(sampling_control)) != length(sampling_control) ||
       any(!names(sampling_control) %in% valid))) {
    stop("Supply named adaptive sampling controls from msgdum().", call. = FALSE)
  }
  x$coverage <- .coverage_fraction(coverage, "coverage")
  x$sampling_control <- sampling_control
  x
}

.msgdum_adaptive_sets <- function(x, environment, xy, n_sets, transformed = TRUE) {
  args <- c(list(environment = environment, order = x$order, coverage = x$coverage,
                 min_sets = n_sets, coordinates = xy, lonlat = x$lonlat,
                 geographic = !is.null(xy), transformed = transformed,
                 position = x$position,
                 spread_only = identical(x$model, "spread_only")), x$sampling_control)
  .msgdum_adaptive_result(do.call(msgdum_sampling, args), x$order)
}

.msgdum_adaptive_result <- function(design, order) {
  result <- design$results[[as.character(order)]]
  budget <- design$uncertainty$selection_summary
  if (!is.null(budget)) budget <- budget[budget$order == order, , drop = FALSE]
  diagnostics <- result[c("order", "n_sets", "exact", "total_combinations", "coverage", "audit",
    "fresh_audit", "participation", "fresh_participation", "site_coverage", "history",
    "termination", "converged", "regression")]
  diagnostics$n_sites <- length(result$fresh_participation)
  diagnostics$audit_passed <- unname(result$fresh_audit[["coverage"]] >= design$target)
  diagnostics$budget <- budget
  list(idx = result$fresh_sets, weights = result$fresh_weights,
       predictors = names(design$environmental_scaling$retained)[design$environmental_scaling$retained],
       diagnostics = diagnostics)
}

.msgdum_prepare <- function(x, sites, sampling, n_sets, reference = NULL, sets = NULL) {
  community <- x$community[sites, , drop = FALSE]
  environment <- x$environment[sites, , drop = FALSE]
  xy <- if (x$geographic) x$coordinates[sites, , drop = FALSE]
  strata <- x$strata[sites]
  if (is.null(strata) && sampling == "environmental") {
    first <- environment[[1L]]
    breaks <- unique(stats::quantile(first, seq(0, 1, .25), names = FALSE))
    strata <- if (length(breaks) > 1L) cut(first, breaks, include.lowest = TRUE) else rep(1L, length(first))
  }
  if (is.null(sets)) {
    sets <- if (sampling == "plan") .plan_sets(x$plan, community, x$order) else if (sampling == "auto") {
      .msgdum_adaptive_sets(x, environment, xy, n_sets, transformed = is.null(reference))
    } else {
      .msgdum_sets(community, x$order, sampling, n_sets, strata)
    }
  }
  retained <- sets$predictors
  if (!is.null(reference)) {
    basis <- if (is.null(x$architecture)) reference$environment_basis else reference$reference$environment_basis
    retained <- names(basis$center)
  }
  if (!is.null(retained)) environment <- environment[, retained, drop = FALSE]
  diagnostics <- if (sampling == "auto") list(sampling_diagnostics = sets$diagnostics)
  if (!is.null(x$architecture)) {
    design <- msgdum_component_design(environment, sets$idx, model = x$model,
                 coordinates = xy, reference = reference, lonlat = x$lonlat,
                 position = x$position)
    return(c(list(design = design, response = msgdum_component_response(community, sets$idx),
                  weights = sets$weights), diagnostics))
  }
  response <- .gdum_group_response(community, sets$idx,
                                   if (x$type == "abundance") "relative" else "total")
  keep <- response$keep
  if (!all(keep)) {
    sets$idx <- sets$idx[keep, , drop = FALSE]
    sets$weights <- sets$weights[keep]
    response$y <- response$y[keep]
    response$trials <- response$trials[keep]
  }
  distance <- if (!is.null(xy)) site_distances(xy, x$lonlat)
  design <- .gdum_prepare_position(environment, sets$idx, distance, reference, x$position)
  c(design, list(response = response$y, trials = response$trials, weights = sets$weights), diagnostics)
}

.msgdum_fit <- function(x, prepared) {
  if (!is.null(x$architecture)) {
    msgdum_fit_components(prepared$design, prepared$response, architecture = x$architecture,
                        ridge = x$ridge, sampling_weights = prepared$weights)
  } else if (inherits(prepared$design, "ugdm_compact_position_design")) {
    .gdum_stream_fit(prepared$design, prepared$response, prepared$trials,
                     prepared$weights, x$ridge)
  } else {
    msgdum_fit_position(prepared$design, prepared$response, trials = prepared$trials,
                      ridge = x$ridge, sampling_weights = prepared$weights)
  }
}

# One model, or a list of models when several orders are requested. The same
# seed applies to every order, so each model equals its separate fit.
.msgdum_fit_orders <- function(x, seed) {
  orders <- x$order
  models <- lapply(orders, function(k) {
    x$order <- k
    .msgdum_run(x, seed)
  })
  if (length(orders) == 1L) models[[1L]] else .new_orders(models, orders)
}

.msgdum_run <- function(x, seed) {
  sites <- seq_len(nrow(x$community))
  draw <- function() .msgdum_prepare(x, sites, x$sampling, x$n_sets)
  prepared <- if (is.null(seed)) draw() else withr::with_seed(seed, draw())
  engine <- .msgdum_fit(x, prepared)
  structure(list(settings = x, engine = engine, training = prepared, seed = seed), class = "msgdum")
}

#' @export
predict.msgdum <- function(object, newdata = NULL, ...) {
  if (!is.null(newdata)) {
    stop("predict() returns fitted group values. Use the low-level prediction functions for a new design.",
         call. = FALSE)
  }
  if (is.null(object$settings$architecture)) {
    msgdum_predict(object$engine, object$training$design)
  } else {
    msgdum_predict_components(object$engine, object$training$design)
  }
}

.msgdum_scores <- function(training, predicted, evaluation = training) {
  if (is.matrix(training$response)) {
    w <- training$weights / sum(training$weights)
    means <- colSums(training$response * w)
    out <- .component_assessment(evaluation$response, predicted, means, evaluation$weights)
    return(out[c("component", "D2", "RMSE")])
  }
  w_train <- .model_weights(length(training$response), training$trials, sampling_weights = training$weights)
  w_eval <- .model_weights(length(evaluation$response), evaluation$trials, sampling_weights = evaluation$weights)
  w_train <- w_train / sum(w_train)
  w_eval <- w_eval / sum(w_eval)
  y <- evaluation$response
  mean_train <- sum(training$response * w_train)
  null <- .binom_dev(y, rep(mean_train, length(y)), w_eval)
  data.frame(component = "total",
             D2 = if (null > 0 && !all(y[w_eval > 0] == mean_train)) {
               1 - .binom_dev(y, predicted, w_eval) / null
             } else NA_real_,
             RMSE = sqrt(sum(w_eval * (y - predicted)^2)))
}

#' @export
summary.msgdum <- function(object, ...) {
  x <- object$settings
  structure(list(order = x$order, type = x$type, predictors = names(x$environment),
                 sites = nrow(x$community), groups = length(object$training$weights),
                 sampling = x$sampling, architecture = x$architecture,
                 converged = object$engine$converged,
                 metrics = .msgdum_scores(object$training, stats::predict(object)),
                 sampling_diagnostics = object$training$sampling_diagnostics),
            class = "summary_msgdum")
}

#' @export
print.summary_msgdum <- function(x, ...) {
  cat("Multisite GDUM, order ", x$order, "\n", x$sites, " sites, ", x$groups,
      " groups (", x$sampling, " sampling)\n", sep = "")
  cat("Predictors:", paste(x$predictors, collapse = ", "), "\n")
  if (!is.null(x$sampling_diagnostics)) {
    d <- x$sampling_diagnostics
    cat("Adaptive budget:", d$termination, " | pilot audit:",
        format(d$audit[["coverage"]], digits = 3), " | fitting sample audit:",
        format(d$fresh_audit[["coverage"]], digits = 3), "\n")
  }
  cat("Converged:", if (x$converged) "yes" else "no", "\n\n")
  cat("Training fit\n")
  print(x$metrics, row.names = FALSE, ...)
  invisible(x)
}

#' @export
print.msgdum <- function(x, ...) {
  print(summary(x), ...)
  invisible(x)
}
