#' Bayesian bootstrap of fitted MS-GDUM coefficients
#'
#' Draw Dirichlet weights over sites, shared by all supplied orders. Within
#' each draw, sample groups with probabilities proportional to the product
#' of their site weights and refit with the original training transformations,
#' ridge penalty and coefficients as starting values.
#'
#' @param model An additive model fitted with [msgdum()] or
#'   [msgdum_components()] at one or several orders, or a list of models at
#'   distinct orders fitted to the same sites, data and response.
#' @param draws Number of bootstrap draws, at least two (default 99).
#' @param level Central pointwise interval probability in `(0, 1)`
#'   (default 0.90).
#' @param seed Optional seed for the site weights and group draws.
#' @param cores Number of parallel workers for refits (default two).
#' @param n_sets Combinations per refit, one value or one per model. By default,
#'   as many as the model was fitted to. More combinations give narrower
#'   intervals until only the uncertainty due to sites remains.
#' @param checks Number of draws that are refitted with the same site weights and
#'   new combinations (default 20). [msgdum_precision()] uses them to show how
#'   much wider the intervals are because combinations are sampled. Zero omits
#'   the check.
#' @return A `msgdum_bootstrap` object. `results` is a list named by order,
#'   each with a draw-by-coefficient matrix, the original `estimate`,
#'   a logical `converged` vector and a parallel `failure` vector of
#'   diagnostic messages (`NA` for success). `partition` holds the explained
#'   deviance and term variances of each draw, used by
#'   [msgdum_variance_partition()]. `repeats` has the coefficients of the
#'   checks and `n_sets` the combinations per refit. The output also records the
#'   shared `site_weights` matrix, per-draw `group_seeds`, `draws` and
#'   `level`. Failed fits have missing coefficient rows.
#'
#'   For component models, coefficient names start with the equation, such as
#'   `total:` or `share:`, and every draw also refits the equations used by
#'   [msgdum_variance_partition()].
#' @section Assumptions and limitations:
#'   The bootstrap assumes exchangeable sites and conditions on the fitted
#'   basis, regularisation, and observed lake pool. Finite group sampling
#'   contributes numerical variability, which [msgdum_precision()] measures. Independent site weights do not
#'   account for spatial dependence or complex survey designs. Use
#'   [msgdum_effects()] for pointwise intervals and inspect the convergence
#'   record before interpretation.
#' @seealso [sample_site_weights()], [sample_sets_weighted()], [msgdum_effects()]
#' @references
#'   Rubin, D. B. (1981). The Bayesian bootstrap. *Annals of Statistics* 9,
#'   130–134. \doi{10.1214/aos/1176345338}.
#' @examples
#' sim <- simulate_metacommunity(35, 40, seed = 12)
#' model <- msgdum(sim$community, sim$environment, order = 3, n_sets = 250,
#'                 position = "linear", seed = 12)
#' uncertainty <- msgdum_bootstrap(model, draws = 9)
#' msgdum_effects(model, uncertainty = uncertainty)$magnitude
#' @export
msgdum_bootstrap <- function(model, draws = 99L, level = 0.90, seed = 111L, cores = 2L,
                             n_sets = NULL, checks = 20L) {
  if (inherits(model, "msgdum")) model <- list(model)
  if (!is.list(model) || !length(model) ||
      !all(vapply(model, function(m) .gdum_is_additive(m) || .gdum_is_component(m), logical(1)))) {
    stop("Supply additive models fitted with msgdum() or msgdum_components().", call. = FALSE)
  }
  draws <- .set_design_integer(draws, "draws", 2L)
  cores <- .set_design_integer(cores, "cores", 1L)
  checks <- min(.set_design_integer(checks, "checks", 0L), draws)
  if (!is.null(n_sets)) {
    if (!length(n_sets) %in% c(1L, length(model))) stop("Supply one n_sets value or one per model.", call. = FALSE)
    n_sets <- rep_len(vapply(n_sets, .set_design_integer, integer(1L), name = "n_sets"), length(model))
  }
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) {
    stop("Supply an interval level strictly between zero and one.", call. = FALSE)
  }
  orders <- vapply(model, function(m) m$settings$order, integer(1))
  if (anyDuplicated(orders)) stop("Supply models at distinct orders.", call. = FALSE)
  settings <- .gdum_bootstrap_settings(model[[1L]])
  if (!all(vapply(model, function(m) identical(.gdum_bootstrap_settings(m), settings), logical(1)))) {
    stop("Supply models fitted to the same site data, response and geographic settings.", call. = FALSE)
  }
  n <- nrow(settings$community)
  distance <- if (settings$geographic) {
    site_distances(as.matrix(settings$coordinates), lonlat = settings$lonlat)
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
    weights <- sample_site_weights(n, draws = draws)
    seeds <- sample.int(.Machine$integer.max, draws)
    check_seeds <- if (checks) sample.int(.Machine$integer.max, checks)
    results <- lapply(seq_along(model), function(i) {
      .gdum_bootstrap_refits(model[[i]], settings$community, distance, weights, seeds, cluster,
                             n_sets[i], check_seeds)
    })
    names(results) <- as.character(orders)
    structure(list(results = results, site_weights = weights, group_seeds = seeds,
                   draws = draws, level = level, settings = settings),
              class = "msgdum_bootstrap")
  }
  if (is.null(seed)) draw() else withr::with_seed(seed, draw())
}

#' @export
print.msgdum_bootstrap <- function(x, ...) {
  cat("Bayesian bootstrap of multisite GDUM: ", x$draws, " draws of site weights, ",
      100 * x$level, "% intervals\n\n", sep = "")
  print(data.frame(order = as.integer(names(x$results)),
                   converged = vapply(x$results, function(r) sum(r$converged), 0L)), row.names = FALSE)
  cat("\nPass it as `uncertainty` to msgdum_effects(), msgdum_variance_partition() or plot().\n")
  invisible(x)
}

.gdum_is_additive <- function(model) {
  inherits(model, "msgdum") && inherits(model$engine, "ugdm_position_fit") &&
    !isTRUE(model$engine$spread_only)
}

.gdum_is_component <- function(model) {
  inherits(model, "msgdum") && inherits(model$engine, "ugdm_component_fit") &&
    model$engine$model == "additive"
}

.gdum_bootstrap_settings <- function(model) {
  if (.gdum_is_component(model)) {
    return(model$settings[c("community", "environment", "coordinates", "lonlat", "geographic",
                            "type", "architecture")])
  }
  list(community = model$settings$community, environment = model$settings$environment,
       coordinates = model$settings$coordinates, lonlat = model$settings$lonlat,
       geographic = model$engine$has_distance, type = model$settings$type)
}

.gdum_bootstrap_reference <- function(model) {
  d <- model$training$design
  if (.gdum_is_component(model)) {
    return(list(basis = d$reference, position = d$position, ridge = model$engine$ridge, groups = nrow(d$idx)))
  }
  list(basis = d$basis, position = d$position, dist_range = d$dist_range,
       ridge = model$engine$strengths[["ridge"]], groups = nrow(d$idx))
}

.gdum_bootstrap_estimate <- function(model) {
  if (!.gdum_is_component(model)) return(model$engine$coef)
  d <- model$training$design
  columns <- c("intercept", colnames(d$dir), colnames(d$geo), colnames(d$pos))[model$engine$keep]
  .component_coefficients(model$engine$fits, columns)
}

.component_coefficients <- function(fits, columns) {
  unlist(lapply(names(fits), function(k) {
    stats::setNames(as.numeric(fits[[k]]$coef), paste(k, columns, sep = ":"))
  }))
}

.gdum_bootstrap_refits <- function(model, community, distance, weights, seeds, cluster,
                                   n_sets = NULL, check_seeds = NULL) {
  prepared <- if (.gdum_is_component(model)) .component_bootstrap_prepare(model, distance) else
    .gdum_bootstrap_prepare(model)
  if (!is.null(n_sets)) prepared$groups <- n_sets
  estimate <- .gdum_bootstrap_estimate(model)
  draws <- ncol(weights)
  # Checks repeat the first draws with the same site weights and new groups.
  weights <- cbind(weights, weights[, seq_along(check_seeds), drop = FALSE])
  seeds <- c(seeds, check_seeds)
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
  repeats <- if (length(check_seeds)) {
    do.call(rbind, lapply(results[-seq_len(draws)], function(x) {
      stats::setNames(if (is.character(x)) rep(NA_real_, length(estimate)) else x$coef, names(estimate))
    }))
  }
  results <- results[seq_len(draws)]
  b <- seq_len(draws)
  failure <- vapply(results, function(x) if (is.character(x)) x else NA_character_, character(1))
  output <- matrix(NA_real_, nrow = length(b), ncol = length(estimate),
                   dimnames = list(NULL, names(estimate)))
  good <- is.na(failure)
  partition <- NULL
  if (any(good)) {
    output[good, ] <- do.call(rbind, lapply(results[good], `[[`, "coef"))
    values <- do.call(rbind, lapply(results[good], `[[`, "partition"))
    partition <- matrix(NA_real_, length(b), ncol(values), dimnames = list(NULL, colnames(values)))
    partition[good, ] <- values
  }
  list(order = prepared$order, coefficients = output, partition = partition, converged = good, failure = failure,
       estimate = estimate, reference = .gdum_bootstrap_reference(model), repeats = repeats,
       n_sets = prepared$groups)
}

.gdum_bootstrap_prepare <- function(model) {
  d <- model$training$design
  ref <- .gdum_bootstrap_reference(model)
  env <- model$settings$environment[, d$vars, drop = FALSE]
  component <- if (model$settings$type == "abundance") "relative" else "total"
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
  prepared
}

.component_bootstrap_prepare <- function(model, distance) {
  d <- model$training$design
  engine <- model$engine
  fits <- .component_part_fits(model)
  base <- d$reference
  if (!is.null(base$dist_basis)) base$dist_basis <- stats::predict(base$dist_basis, c(0, 1))
  list(order = d$order, groups = nrow(d$idx), env = model$settings$environment[, d$vars, drop = FALSE],
       base = base, dist_range = if (!is.null(distance)) .pair_distance_range(distance),
       equations = names(fits), start = lapply(fits, `[`, "coef"), fitted = names(engine$fits),
       columns = c("intercept", colnames(d$dir), colnames(d$geo), colnames(d$pos))[engine$keep],
       engine = engine[c("model", "position", "architecture", "ridge", "transform", "keep", "direction")])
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
      sample_sets_weighted(weights[, b], model$order, n_sets = model$groups, seed = seeds[b])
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
    if (!is.null(model$engine)) {
      return(.component_bootstrap_fit(model, community, distance, idx, multiplicity))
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
    list(coef = fit$coef, partition = .gdum_term_variances(design, fit, response$y,
      .model_weights(length(response$y), response$trials, sampling_weights = multiplicity)))
  }, error = function(e) conditionMessage(e))
}

.component_bootstrap_fit <- function(model, community, distance, idx, multiplicity) {
  engine <- model$engine
  design <- msgdum_position_design(msgdum_design(model$env, idx, dist_matrix = distance,
    reference = model$base, dist_range = model$dist_range), model$env, engine$position)
  design$model <- engine$model
  response <- msgdum_component_response(community, idx)
  refit <- .component_refit(design, response, engine, model$equations, multiplicity, model$start)
  if (!all(vapply(refit$fits, function(f) f$converged, NA))) stop("Optimizer did not converge.", call. = FALSE)
  coef <- .component_coefficients(refit$fits[model$fitted], model$columns)
  if (!all(is.finite(coef))) stop("Nonfinite fitted coefficients.", call. = FALSE)
  list(coef = coef, partition = .component_term_variances(design, response, refit$fits, engine, refit$weights, refit$X))
}

.gdum_bootstrap_result <- function(model, uncertainty) {
  if (!inherits(uncertainty, "msgdum_bootstrap")) {
    stop("Supply uncertainty from msgdum_bootstrap().", call. = FALSE)
  }
  draw <- uncertainty$results[[as.character(model$settings$order)]]
  if (is.null(draw) || !identical(uncertainty$settings, .gdum_bootstrap_settings(model)) ||
      !identical(draw$estimate, .gdum_bootstrap_estimate(model)) ||
      !identical(draw$reference, .gdum_bootstrap_reference(model))) {
    stop("The bootstrap results must belong to this fitted model.", call. = FALSE)
  }
  draw
}

.gdum_effect_limits <- function(model, uncertainty) {
  draw <- .gdum_bootstrap_result(model, uncertainty)
  coefficients <- draw$coefficients
  if (.gdum_is_component(model)) {
    coefficients <- coefficients[, startsWith(colnames(coefficients), "total:"), drop = FALSE]
  }
  use <- coefficients[draw$converged, , drop = FALSE]
  if (nrow(use) < ceiling(.95 * uncertainty$draws)) use <- NULL
  tail <- (1 - uncertainty$level) / 2
  function(basis, columns) {
    if (is.null(use)) return(matrix(NA_real_, nrow(basis), 2L))
    curves <- basis %*% t(use[, columns, drop = FALSE])
    t(apply(curves, 1L, stats::quantile, probs = c(tail, 1 - tail), names = FALSE))
  }
}
