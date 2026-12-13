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
#' @param cores Number of parallel workers for refits (default two).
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
msgdum_bootstrap <- function(models, draws = 99L, level = 0.90, seed = 111L, cores = 2L) {
  if (inherits(models, "msgdum")) models <- list(models)
  if (!is.list(models) || !length(models) ||
      !all(vapply(models, .gdum_is_additive, logical(1)))) {
    stop("Supply additive models fitted with msgdum().", call. = FALSE)
  }
  draws <- .set_design_integer(draws, "draws", 2L)
  cores <- .set_design_integer(cores, "cores", 1L)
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
  cluster <- NULL
  if (cores > 1L) {
    progress <- isTRUE(getOption("multisite.bootstrap.progress"))
    cluster_args <- list(names = min(cores, draws))
    if (progress) cluster_args$outfile <- ""
    cluster <- withr::with_preserve_seed(do.call(parallel::makePSOCKcluster, cluster_args))
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    parallel::clusterCall(cluster, function(paths, rng, progress) {
      .libPaths(paths)
      do.call(RNGkind, as.list(rng))
      options(multisite.bootstrap.progress = progress)
      NULL
    }, .libPaths(), RNGkind(), progress)
  }
  draw <- function() {
    weights <- sample_site_weights(n, ndraw = draws)
    seeds <- sample.int(.Machine$integer.max, draws)
    results <- lapply(models, .gdum_bootstrap_refits, settings$community, distance, weights, seeds, cluster)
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

.gdum_bootstrap_refits <- function(model, community, distance, weights, seeds, cluster) {
  d <- model$training$design
  ref <- .gdum_bootstrap_reference(model)
  env <- model$settings$environment[, d$vars, drop = FALSE]
  component <- if (model$settings$type == "abundance") "relative" else "total"
  estimate <- model$engine$coef
  base <- model$training$base[c("environment_basis", "dist_basis", "dist_range")]
  if (!is.null(base$dist_basis)) {
    # Keep the original knots and range without sending the training-sized
    # array of evaluated distances to each worker.
    base$dist_basis <- stats::predict(base$dist_basis, c(0, 1))
  }
  prepared <- list(order = d$order, env = env, component = component, groups = ref$groups,
    position = ref$position, ridge = ref$ridge, start = model$engine,
    base = base)
  if (inherits(d, "ugdm_compact_position_design")) {
    d$idx <- NULL
    prepared$compact <- d
  }
  b <- seq_len(ncol(weights))
  results <- if (is.null(cluster)) {
    lapply(b, .gdum_bootstrap_draw, prepared, community, distance, weights, seeds)
  } else {
    # Load the fixed data and basis once per worker. Send only the draw index
    # during the load-balanced fit.
    parallel::clusterCall(cluster, .gdum_bootstrap_install,
                          prepared, community, distance, weights, seeds)
    parallel::parLapplyLB(cluster, b, .gdum_bootstrap_worker, chunk.size = 1L)
  }
  failure <- vapply(results, function(x) if (is.character(x)) x else NA_character_, character(1))
  output <- matrix(NA_real_, nrow = length(b), ncol = length(estimate),
                   dimnames = list(NULL, names(estimate)))
  good <- is.na(failure)
  if (any(good)) output[good, ] <- do.call(rbind, results[good])
  list(order = d$order, coefficients = output, converged = good, failure = failure,
       estimate = estimate, reference = ref)
}

.gdum_bootstrap_install <- function(model, community, distance, weights, seeds) {
  assign(".multisite_bootstrap_refit", function(j) {
    .gdum_bootstrap_draw(j, model, community, distance, weights, seeds)
  }, envir = .GlobalEnv)
  NULL
}

.gdum_bootstrap_worker <- function(j) {
  get(".multisite_bootstrap_refit", envir = .GlobalEnv, inherits = FALSE)(j)
}

.gdum_bootstrap_draw <- function(b, model, community, distance, weights, seeds) {
  tryCatch({
    idx <- if (model$groups < 10000L) {
      sample_sets_weighted(weights[, b], model$order, M = model$groups, seed = seeds[b])
    } else {
      withr::with_seed(seeds[b], cps_sets_dp_cpp(weights[, b], model$order, model$groups))
    }
    multiplicity <- NULL
    if (model$order == 2L && nrow(idx) >= 10000L && nrow(community) <= 2^26) {
      # Identical pair rows have identical features and responses. Accumulate
      # their contributions as weights while retaining the full draw budget.
      keys <- as.double(idx[, 1L] - 1L) * nrow(community) + idx[, 2L]
      unique_rows <- !duplicated(keys)
      multiplicity <- tabulate(match(keys, keys[unique_rows]), nbins = sum(unique_rows))
      idx <- idx[unique_rows, , drop = FALSE]
    }
    response <- .gdum_group_response(community, idx, component = model$component)
    keep <- response$keep
    if (!all(keep)) {
      idx <- idx[keep, , drop = FALSE]
      response$y <- response$y[keep]
      response$trials <- response$trials[keep]
      multiplicity <- multiplicity[keep]
    }
    if (!is.null(model$compact)) {
      design <- model$compact
      design$idx <- idx
    } else {
      prepared <- .gdum_prepare_position(model$env, idx, distance, model$base, model$position)
      design <- prepared$design
      rm(prepared, idx)
    }
    if (inherits(design, "ugdm_compact_position_design")) {
      fit <- .gdum_stream_fit(design, response$y, response$trials, multiplicity,
                              model$ridge, model$start, assessment = FALSE)
    } else {
      design$position_variance <- design$mean_position <- design$outside <- NULL
      fit <- msgdum_fit_position(design, response$y, trials = response$trials,
                                 sampling_weights = multiplicity,
                                 ridge = model$ridge, start = model$start)
    }
    if (!isTRUE(fit$converged)) stop("Optimizer did not converge.", call. = FALSE)
    if (!all(is.finite(fit$coef))) stop("Nonfinite fitted coefficients.", call. = FALSE)
    if (isTRUE(getOption("multisite.bootstrap.progress"))) {
      message(sprintf("Order %d, bootstrap draw %d/%d converged", model$order, b, ncol(weights)))
    }
    fit$coef
  }, error = function(e) conditionMessage(e))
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
