#' Bayesian bootstrap of fitted MS-GDUM coefficients
#'
#' Draw Dirichlet weights over sites, shared by all supplied orders. Within
#' each draw, sample groups with probabilities proportional to the product
#' of their site weights and refit with the original training transformations,
#' ridge penalty and coefficients as starting values.
#'
#' @param models An additive model fitted with [msgdum()], or a list of such
#'   models at distinct orders fitted to the same sites, data and response.
#'   Component models are unsupported.
#' @param draws Number of bootstrap draws, at least two (default 99).
#' @param level Central pointwise interval probability in `(0, 1)`
#'   (default 0.90).
#' @param seed Optional seed for the site weights and group draws.
#' @return A `msgdum_bootstrap` object. `results` is a list named by order,
#'   each with a draw-by-coefficient matrix, the original `estimate`,
#'   a logical `converged` vector and a parallel `failure` vector of
#'   diagnostic messages (`NA` for success). The output also records the
#'   shared `site_weights` matrix, per-draw `group_seeds`, `draws` and
#'   `level`. Failed fits have missing coefficient rows.
#' @section Assumptions and limitations:
#'   The bootstrap assumes exchangeable sites and conditions on the fitted
#'   basis, regularisation, and observed lake pool. Finite group sampling
#'   contributes numerical variability. Independent site weights do not
#'   account for spatial dependence or complex survey designs. Use
#'   [msgdum_effects()] for pointwise intervals and inspect the convergence
#'   record before interpretation.
#' @seealso [sample_site_weights()], [sample_sets_weighted()], [msgdum_effects()]
#' @references
#'   Rubin, D. B. (1981). The Bayesian bootstrap. *Annals of Statistics* 9,
#'   130–134. \doi{10.1214/aos/1176345338}.
#' @examples
#' sim <- simulate_metacommunity(35, 40, seed = 12)
#' model <- msgdum(sim$comm, sim$env, order = 3, n_sets = 250,
#'                 position = "linear", seed = 12)
#' uncertainty <- msgdum_bootstrap(model, draws = 9)
#' msgdum_effects(model, uncertainty = uncertainty)$position
#' @export
msgdum_bootstrap <- function(models, draws = 99L, level = 0.90, seed = 111L) {
  if (inherits(models, "msgdum")) models <- list(models)
  if (!is.list(models) || !length(models) ||
      !all(vapply(models, .gdum_is_additive, logical(1)))) {
    stop("Supply additive models fitted with msgdum().", call. = FALSE)
  }
  draws <- .set_design_integer(draws, "draws", 2L)
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) {
    stop("Supply an interval level strictly between zero and one.", call. = FALSE)
  }
  orders <- vapply(models, function(m) m$settings$order, integer(1))
  if (anyDuplicated(orders)) stop("Supply models at distinct orders.", call. = FALSE)
  settings <- .gdum_bootstrap_settings(models[[1L]])
  if (!all(vapply(models, function(m) identical(.gdum_bootstrap_settings(m), settings), logical(1)))) {
    stop("Supply models fitted to the same site data, response and geographic settings.", call. = FALSE)
  }
  n <- nrow(settings$community)
  distance <- if (settings$geographic) {
    coords_dist(as.matrix(settings$coordinates), lonlat = settings$lonlat)
  }
  draw <- function() {
    weights <- sample_site_weights(n, ndraw = draws)
    seeds <- sample.int(.Machine$integer.max, draws)
    results <- lapply(models, .gdum_bootstrap_refits, settings$community, distance, weights, seeds)
    names(results) <- as.character(orders)
    structure(list(results = results, site_weights = weights, group_seeds = seeds,
                   draws = draws, level = level, settings = settings),
              class = "msgdum_bootstrap")
  }
  if (is.null(seed)) draw() else withr::with_seed(seed, draw())
}

.gdum_is_additive <- function(model) {
  inherits(model, "msgdum") && inherits(model$engine, "ugdm_position_fit") &&
    !isTRUE(model$engine$spread_only)
}

.gdum_bootstrap_settings <- function(model) {
  list(community = model$settings$community, environment = model$settings$environment,
       coordinates = model$settings$coordinates, lonlat = model$settings$lonlat,
       geographic = model$engine$has_distance, type = model$settings$type)
}

.gdum_bootstrap_reference <- function(model) {
  d <- model$training$design
  list(basis = d$basis, position = d$position, dist_range = d$dist_range,
       ridge = model$engine$strengths[["ridge"]], groups = nrow(d$idx))
}

.gdum_bootstrap_refits <- function(model, community, distance, weights, seeds) {
  d <- model$training$design
  ref <- .gdum_bootstrap_reference(model)
  env <- model$settings$environment[, d$vars, drop = FALSE]
  component <- if (model$settings$type == "abundance") "relative" else "total"
  estimate <- model$engine$coef
  output <- matrix(NA_real_, nrow = ncol(weights), ncol = length(estimate),
                   dimnames = list(NULL, names(estimate)))
  failure <- rep(NA_character_, ncol(weights))
  for (b in seq_len(ncol(weights))) {
    result <- tryCatch({
      idx <- sample_sets_weighted(weights[, b], d$order, M = ref$groups, seed = seeds[b])
      response <- msgdum_response(community, idx, component = component)
      keep <- response$keep
      base <- msgdum_design(env, idx[keep, , drop = FALSE], dist_matrix = distance,
                            ref = model$training$base)
      design <- msgdum_position_design(base, env, position = ref$position)
      fit <- msgdum_fit_position(design, response$y[keep], trials = response$trials[keep],
                                 ridge = ref$ridge, start = model$engine)
      if (!isTRUE(fit$converged)) stop("Optimizer did not converge.", call. = FALSE)
      if (!all(is.finite(fit$coef))) stop("Nonfinite fitted coefficients.", call. = FALSE)
      fit$coef
    }, error = function(e) conditionMessage(e))
    if (is.character(result)) failure[b] <- result else output[b, ] <- result
  }
  list(order = d$order, coefficients = output, converged = is.na(failure), failure = failure,
       estimate = estimate, reference = ref)
}

.gdum_effect_limits <- function(model, uncertainty) {
  if (!inherits(uncertainty, "msgdum_bootstrap")) {
    stop("Supply uncertainty from msgdum_bootstrap().", call. = FALSE)
  }
  draw <- uncertainty$results[[as.character(model$settings$order)]]
  if (is.null(draw) || !identical(uncertainty$settings, .gdum_bootstrap_settings(model)) ||
      !identical(draw$estimate, model$engine$coef) ||
      !identical(draw$reference, .gdum_bootstrap_reference(model))) {
    stop("The bootstrap results must belong to this fitted model.", call. = FALSE)
  }
  use <- draw$coefficients[draw$converged, , drop = FALSE]
  if (nrow(use) < ceiling(.95 * uncertainty$draws)) use <- NULL
  tail <- (1 - uncertainty$level) / 2
  function(basis, columns) {
    if (is.null(use)) return(matrix(NA_real_, nrow(basis), 2L))
    curves <- basis %*% t(use[, columns, drop = FALSE])
    t(apply(curves, 1L, stats::quantile, probs = c(tail, 1 - tail), names = FALSE))
  }
}
