#' Relative-abundance components for multisite GDUM
#'
#' Occupancy sums mean site proportions for taxa absent from any member of
#' the set. Heterogeneity sums mean minus minimum proportions among taxa
#' present throughout. Both use the original site total as denominator.
#' @param community Nonnegative sites-by-species matrix with positive row totals.
#' @param sets Integer matrix of distinct site indices, one set per row.
#' @return A response matrix with `total`, `occupancy` and `heterogeneity`
#'   columns and the original set indices.
#' @examples
#' set.seed(1)
#' n <- 40
#' env <- data.frame(phosphorus = rnorm(n), water = rnorm(n))
#' community <- cbind(1, matrix(rpois(n * 9, 1), n))
#' sets <- sample_sets(n, 3, 300)
#' y <- ugdm_component_response(community, sets)
#' head(y)
#' # occupancy + heterogeneity = total
#' all.equal(y[, "occupancy"] + y[, "heterogeneity"], y[, "total"])
#' @export
ugdm_component_response <- function(community, sets) {
  if (anyNA(community)) stop("Supply complete community observations.")
  q <- .conditional_community(community, relative = TRUE)
  idx <- .species_indices(sets, nrow(q))
  storage.mode(idx) <- "integer"
  parts <- relative_partition_cpp(q, idx)
  parts <- parts / pmax(1, rowSums(parts))
  structure(cbind(total = pmin(1, rowSums(parts)), occupancy = parts[, 1L],
    heterogeneity = parts[, 2L]), sets = idx, class = c("ugdm_component_response", "matrix", "array"))
}

#' Design for component-specific multisite GDUM
#'
#' Uses the existing nonlinear spread and position bases. The additive
#' I-splines can already produce different effects for the same raw spread
#' at different positions; position terms are an addition to, not a
#' replacement of, the spread curves.
#' @param environment Numeric environmental data, one row per site.
#' @param sets Site index matrix as in [ugdm_component_response()].
#' @param model Spread alone, or spread with additive nonlinear position.
#'   Defaults to the reference model if supplied.
#' @param coordinates Optional two-column site coordinates (easting and northing,
#'   or longitude and latitude if `lonlat = TRUE`). They give the geographic
#'   distance term and, unless `coordinate_position = FALSE`, two further
#'   predictors, `easting` and `northing`.
#' @param reference Optional training design or component fit. Reuses its basis.
#' @param lonlat Use great-circle distance for longitude and latitude.
#' @param coordinate_position Add the site coordinates as predictors named
#'   `easting` and `northing`, so each has a spread effect (how far apart the
#'   sites of a set are east--west or north--south) and a position effect (where
#'   the set lies), in addition to the isotropic geographic-distance curve. This
#'   separates directional gradients, such as latitude, from distance decay
#'   (default `TRUE`; it applies only when `coordinates` are supplied). Planar
#'   coordinates are used as given and should be projected (for example UTM or an
#'   equal-area projection) for large extents. With `lonlat = TRUE` they are
#'   converted to kilometres on an azimuthal equidistant projection centred on the
#'   mean of the training sites, which is exact from that centre and distorts
#'   increasingly towards the edge of a continent-sized extent. When `reference`
#'   is supplied the reference's choice and projection centre are reused.
#' @return A component design containing training coordinates and set geometry.
#' @examples
#' set.seed(1)
#' n <- 40
#' env <- data.frame(phosphorus = rnorm(n), water = rnorm(n))
#' community <- cbind(1, matrix(rpois(n * 9, 1), n))
#' sets <- sample_sets(n, 3, 300)
#' design <- ugdm_component_design(env, sets)               # additive: spread + position
#' spread_only <- ugdm_component_design(env, sets, "spread_only")  # GDM-like comparator
#' # coordinates add geographic distance and, by default, easting/northing predictors
#' xy <- cbind(runif(n), runif(n))
#' with_space <- ugdm_component_design(env, sets, coordinates = xy)
#' with_space$vars
#' # distance only, no coordinate predictors
#' distance_only <- ugdm_component_design(env, sets, coordinates = xy, coordinate_position = FALSE)
#' @export
ugdm_component_design <- function(environment, sets,
    model = c("additive", "spread_only"), coordinates = NULL,
    reference = NULL, lonlat = FALSE, coordinate_position = TRUE) {
  if (!is.null(reference) && !inherits(reference, c("ugdm_component_fit", "ugdm_component_design"))) {
    stop("Supply a component training design or fit as reference.")
  }
  if (missing(model) && !is.null(reference)) model <- reference$model
  model <- match.arg(model)
  idx <- .species_indices(sets, nrow(environment))
  storage.mode(idx) <- "integer"
  env <- as.data.frame(environment)
  if (!ncol(env) || anyDuplicated(names(env))) stop("Provide uniquely named environmental predictors.")
  xy <- NULL
  distance <- if (!is.null(coordinates)) {
    xy <- as.matrix(coordinates)
    if (!identical(dim(xy), c(nrow(env), 2L)) || !is.numeric(xy) || any(!is.finite(xy))) {
      stop("Supply two finite coordinate columns in site order.")
    }
    coords_dist(xy, lonlat)
  }
  if (!is.logical(coordinate_position) || length(coordinate_position) != 1L || is.na(coordinate_position)) {
    stop("`coordinate_position` must be TRUE or FALSE.")
  }
  ref_cp <- reference$reference$coordinate_position
  cp <- NULL
  if (!is.null(xy) && coordinate_position && (is.null(reference) || !is.null(ref_cp))) {
    cp <- .coordinate_position(xy, lonlat, ref_cp)
    if (any(cp$spec$names %in% names(env))) {
      stop("`environment` already has a column named ", paste(intersect(cp$spec$names, names(env)), collapse = ", "),
           "; rename it or set coordinate_position = FALSE.")
    }
    env <- cbind(env, cp$values)
  }
  if (!is.null(reference) && xor(is.null(distance), is.null(reference$reference$dist_basis))) {
    stop("Training and evaluation must use the same geographic terms.")
  }
  base <- ugdm_design(env, idx, dist_matrix = distance, ref = reference$reference,
    dist_range = if (!is.null(distance)) .pair_distance_range(distance))
  design <- ugdm_position_design(base, env, "nonlinear")
  design$model <- model
  design$reference <- base[c("environment_basis", "dist_basis", "dist_range")]
  design$reference$coordinate_position <- if (!is.null(cp)) cp$spec else ref_cp
  values <- as.matrix(env)
  design$raw_position <- vapply(seq_len(ncol(values)), function(j) {
    rowMeans(matrix(values[idx, j], nrow(idx)))
  }, numeric(nrow(idx)))
  design$raw_spread <- do.call(cbind, lapply(seq_len(ncol(values)), function(j) {
    z <- values[, j] - mean(values[, j])
    mean_pair_isp_cpp(matrix(z, ncol = 1L), z, idx)
  }))
  dim(design$raw_position) <- c(nrow(idx), ncol(values))
  colnames(design$raw_position) <- colnames(design$raw_spread) <- names(env)
  class(design) <- c("ugdm_component_design", class(design))
  design
}

.component_problem <- function(design, ridge) {
  a <- .position_layout(design, !is.null(design$geo))
  groups <- lapply(seq_along(design$vars), function(j) {
    b <- 3L * (j - 1L) + seq_len(3L)
    direction <- list(spread = a$dir[b])
    if (design$model != "spread_only") direction$position <- a$pos[b]
    direction
  })
  names(groups) <- design$vars
  P <- .position_penalties(design, a, c(ridge = ridge))
  if (a$distance) {
    label <- make.unique(c(names(groups), "geographic_distance"))[length(groups) + 1L]
    groups[[label]] <- list(distance = utils::tail(a$dir, ncol(design$geo)))
  }
  list(X = a$X, P = P, groups = groups)
}

.component_transform <- function(problem, keep) {
  diag(ncol(problem$X))[, keep, drop = FALSE]
}

.component_fits <- function(X, P, y, w, architecture, bounded, start = NULL) {
  total <- y[, "total"]
  means <- stats::setNames(colSums(y * (w / sum(w))), colnames(y))
  solve <- function(y, weights, bound, name) {
    initial <- if (is.null(start)) NULL else start[[name]]$coef
    a <- .variant_solution(X, y, weights, P, bound, initial)
    if (!a$converged && !is.null(initial)) a <- .variant_solution(X, y, weights, P, bound)
    a$constant_value <- if (isTRUE(a$constant)) y[which(weights > 0)[1L]] else NA_real_
    a
  }
  out <- list(total = solve(total, w, bounded, "total"))
  if (architecture == "independent") {
    out$occupancy <- solve(y[, "occupancy"], w, integer(), "occupancy")
    out$heterogeneity <- solve(y[, "heterogeneity"], w, integer(), "heterogeneity")
  } else {
    proportion <- y[, "heterogeneity"] / ifelse(total > 0, total, 1)
    w2 <- w * total
    out$share <- if (any(w2 > 0)) solve(pmin(1, proportion), w2, integer(), "share") else
      list(coef = rep(0, ncol(X)), constant_value = .5, converged = TRUE, constant = TRUE,
           projected_gradient = 0)
  }
  attr(out, "share_identified") <- architecture == "coherent" && means["total"] > 0
  out
}

.component_values <- function(fits, X, architecture) {
  fitted <- lapply(fits, function(f) {
    if (is.finite(f$constant_value)) rep(f$constant_value, nrow(X)) else
      stats::plogis(drop(X %*% f$coef))
  })
  total <- fitted$total
  heterogeneity <- if (architecture == "coherent") total * fitted$share else fitted$heterogeneity
  occupancy <- if (architecture == "coherent") total - heterogeneity else fitted$occupancy
  data.frame(shared = 1 - total, total = total, occupancy = occupancy,
    heterogeneity = heterogeneity, closure_error = occupancy + heterogeneity - total)
}

#' Fit independent or coherent component multisite GDUM
#'
#' The coherent model fits total dissimilarity and its heterogeneity share.
#' The share fit uses total as a working weight, so rows with zero total
#' contribute only to the total fit. It estimates the ratio of expected
#' heterogeneity to expected total. Predictions preserve compositional closure.
#' The independent architecture fits all three marginals separately.
#' Spread monotonicity is optional for total and unrestricted for the
#' components or conditional share. The same ridge penalty applies to the
#' spread-only and additive models, so they are comparable.
#' @param design Component design from [ugdm_component_design()].
#' @param response Aligned component response from [ugdm_component_response()].
#' @param architecture Fit independent marginal regressions or a coherent model.
#' @param ridge Nonnegative main-effect ridge penalty.
#' @param monotone_total Constrain the total model's directional coefficients.
#' @param sampling_weights Optional uniform-target importance weights.
#' @param bootstrap Number of Bayesian-bootstrap draws (default 0, none). Each
#'   draw gives every site a Dirichlet(1, ..., 1) weight with mean one, gives a
#'   set the product of the weights of its sites ([site_weights()],
#'   [set_weights()]) and refits the model, so uncertainty comes from the
#'   sites, which are the sampling units, and not from the many overlapping
#'   sets. The draws are kept in `fit$draws` and used automatically by
#'   [summary()], [ugdm_component_effects()] and [ugdm_plot_components()].
#'   Combined with `sampling_weights` by multiplication.
#' @param wsite Optional `n x bootstrap` matrix of site weights to use instead
#'   of new draws, for example the same [site_weights()] matrix at every order
#'   so that draws are paired across orders.
#' @param seed Optional random seed for the draws.
#' @param cores Number of cores for the draws (forked processes, not on
#'   Windows). Each worker works with its own copies of the design matrices, so
#'   with hundreds of thousands of sets use few cores: draws that run out of
#'   memory are dropped with a warning that gives the reason.
#' @return A fit for [ugdm_predict_components()] and [ugdm_component_importance()].
#'   With `bootstrap > 0` it also holds `draws` (a list of refits that share the
#'   design of the fit) and `bootstrap`, a list with the site weights of the kept
#'   draws, their column numbers in the requested draws (`draw`, so that draws
#'   of different models fitted with the same `wsite` can be paired even if some
#'   failed), the effective number of sets of each draw (`ess`) and whether each
#'   draw `converged`.
#' @examples
#' set.seed(1)
#' n <- 40
#' env <- data.frame(phosphorus = rnorm(n), water = rnorm(n))
#' community <- cbind(1, matrix(rpois(n * 9, 1), n))
#' sets <- sample_sets(n, 3, 300)
#' design <- ugdm_component_design(env, sets)
#' y <- ugdm_component_response(community, sets)
#' fit <- ugdm_fit_components(design, y)
#' fit
#' summary(fit)
#' # Bayesian bootstrap over sites: weights go to the sites, a set gets the product
#' boot <- ugdm_fit_components(design, y, bootstrap = 20, seed = 1)
#' summary(boot)
#' @export
ugdm_fit_components <- function(design, response, architecture = c("coherent", "independent"),
    ridge = .001, monotone_total = TRUE, sampling_weights = NULL, bootstrap = 0L,
    wsite = NULL, seed = NULL, cores = 1L) {
  architecture <- match.arg(architecture)
  .component_match_response(design, response)
  if (!is.logical(monotone_total) || length(monotone_total) != 1L || is.na(monotone_total) ||
      !is.numeric(ridge) || length(ridge) != 1L || !is.finite(ridge) || ridge < 0) stop("Invalid penalties or monotonicity.")
  problem <- .component_problem(design, ridge)
  keep <- sort(c(1L, unlist(problem$groups, use.names = FALSE)))
  A <- .component_transform(problem, keep)
  w <- .model_weights(nrow(response), sampling_weights = sampling_weights)
  w <- w / max(w)
  X <- problem$X %*% A
  direction <- unlist(lapply(problem$groups, function(g) unname(g[setdiff(names(g), "position")])),
                     use.names = FALSE)
  bounds <- if (monotone_total) which(keep %in% direction) else integer()
  fits <- .component_fits(X, crossprod(A, problem$P %*% A), response, w, architecture, bounds)
  fit <- structure(list(model = design$model, architecture = architecture, fits = fits,
    keep = keep, transform = A, ridge = ridge,
    direction = if (monotone_total) direction else integer(), weights = w,
    reference = design$reference, order = design$order, vars = design$vars,
    sets = design$idx, share_trials = if (architecture == "coherent") response[, "total"],
    converged = all(vapply(fits, function(f) f$converged, logical(1L))),
    share_identified = attr(fits, "share_identified"), support = .component_support_reference(design, w)),
    class = "ugdm_component_fit")
  if (!is.null(wsite)) bootstrap <- ncol(as.matrix(wsite))
  if (!is.numeric(bootstrap) || length(bootstrap) != 1L || !is.finite(bootstrap) || bootstrap < 0) stop("`bootstrap` must be a non-negative number of draws.")
  if (bootstrap > 0) {
    fit <- .component_bootstrap(fit, design, X, crossprod(A, problem$P %*% A), response, bounds,
                                sampling_weights, as.integer(bootstrap), wsite, seed, cores)
  }
  fit
}

.component_bootstrap <- function(fit, design, X, P, response, bounds, sampling_weights, B, wsite, seed, cores) {
  nsite <- design$n
  if (is.null(wsite)) wsite <- site_weights(nsite, B, seed)
  wsite <- as.matrix(wsite)
  if (!is.numeric(wsite) || ncol(wsite) != B || nrow(wsite) != nsite || any(!is.finite(wsite) | wsite < 0)) {
    stop("`wsite` must be a finite non-negative matrix with one row per site and one column per draw.")
  }
  if (cores > 1L && .Platform$OS.type != "unix") { warning("Forked draws are not available on this system; using one core."); cores <- 1L }
  one <- function(b) tryCatch({
    sw <- set_weights(wsite[, b], design$idx)
    ess <- sum(sw)^2 / sum(sw^2)
    w <- .model_weights(nrow(response), sampling_weights = sw * (if (is.null(sampling_weights)) 1 else sampling_weights))
    w <- w / max(w)
    r <- .component_fits(X, P, response, w, fit$architecture, bounds)
    d <- fit; d$fits <- r; d$weights <- w; d$converged <- all(vapply(r, function(f) f$converged, logical(1L)))
    d$share_identified <- attr(r, "share_identified"); d$draws <- NULL; d$bootstrap <- NULL
    list(fit = d, ess = ess)
  }, error = function(e) list(error = conditionMessage(e)))
  res <- if (cores > 1L) parallel::mclapply(seq_len(B), one, mc.cores = cores, mc.preschedule = FALSE) else lapply(seq_len(B), one)
  ok <- !vapply(res, function(z) is.null(z) || inherits(z, "try-error") || !is.null(z$error), logical(1L))
  if (!all(ok)) {
    msg <- unique(unlist(lapply(res[!ok], function(z) if (is.list(z)) z$error)))
    warning(sum(!ok), " of ", B, " bootstrap draws failed and were dropped (first message: ",
            if (length(msg)) msg[1L] else "unknown", "). `fit$bootstrap$draw` lists the kept draws.")
  }
  res <- res[ok]
  fit$draws <- lapply(res, `[[`, "fit")
  fit$bootstrap <- list(draws = length(res), requested = B, draw = which(ok), site_weights = wsite[, ok, drop = FALSE],
    ess = vapply(res, `[[`, 0, "ess"), converged = vapply(fit$draws, function(d) isTRUE(d$converged), logical(1L)))
  fit
}

.component_match_response <- function(design, response) {
  if (!inherits(design, "ugdm_component_design") ||
      !inherits(response, "ugdm_component_response") ||
      !identical(attr(response, "sets"), design$idx) ||
      !identical(colnames(response), c("total", "occupancy", "heterogeneity")) ||
      any(!is.finite(response) | response < 0 | response > 1) ||
      any(abs(response[, "total"] - response[, "occupancy"] - response[, "heterogeneity"]) > 1e-12)) {
    stop("Supply valid component responses in the design's set order.")
  }
}

.component_prediction_matrix <- function(fit, design) {
  if (!inherits(fit, "ugdm_component_fit") || !inherits(design, "ugdm_component_design") ||
      design$model != fit$model || design$order != fit$order || !identical(design$vars, fit$vars) ||
      !identical(design$reference, fit$reference)) {
    stop("Rebuild the evaluation design with the fitted training reference and order.")
  }
  .position_layout(design, !is.null(design$geo))$X %*% fit$transform
}

#' Predict the component dissimilarities
#' @param fit Fitted component model.
#' @param design Matching new design built with the training reference.
#' @param mask Replace predictions outside observed spread-position support
#'   with missing values.
#' @param ... Support settings for [ugdm_component_support()].
#' @return A data frame with predicted shared composition, total dissimilarity,
#'   occupancy, heterogeneity and the signed component closure error.
#' @examples
#' set.seed(1)
#' n <- 40
#' env <- data.frame(phosphorus = rnorm(n), water = rnorm(n))
#' community <- cbind(1, matrix(rpois(n * 9, 1), n))
#' sets <- sample_sets(n, 3, 300)
#' design <- ugdm_component_design(env, sets)
#' fit <- ugdm_fit_components(design, ugdm_component_response(community, sets))
#' head(ugdm_predict_components(fit, design))
#' # new sets: build the design with the training reference
#' new_sets <- sample_sets(n, 3, 50)
#' new_design <- ugdm_component_design(env, new_sets, reference = fit)
#' head(ugdm_predict_components(fit, new_design))
#' @export
ugdm_predict_components <- function(fit, design, mask = FALSE, ...) {
  out <- .component_values(fit$fits, .component_prediction_matrix(fit, design), fit$architecture)
  if (isTRUE(mask)) out[!ugdm_component_support(fit, design, ...)$supported, ] <- NA_real_
  out
}

# Easting and northing predictors derived from the site coordinates. Planar coordinates are used as given;
# longitude/latitude are projected (azimuthal equidistant, kilometres) about the training centre, which the design stores
# so that evaluation designs reuse the same projection.
.coordinate_position <- function(xy, lonlat, spec = NULL) {
  if (is.null(spec)) {
    centre <- if (lonlat) {
      r <- pi / 180
      c(lon = atan2(mean(sin(xy[, 1L] * r)), mean(cos(xy[, 1L] * r))) / r, lat = mean(xy[, 2L]))
    }
    spec <- list(names = c("easting", "northing"), lonlat = lonlat, centre = centre)
  } else if (!identical(spec$lonlat, lonlat)) {
    stop("Use the same coordinate system (`lonlat`) as the reference.")
  }
  v <- if (spec$lonlat) .azimuthal_equidistant(xy, spec$centre) else unname(xy)
  v <- as.data.frame(v)
  names(v) <- spec$names
  list(values = v, spec = spec)
}

.azimuthal_equidistant <- function(xy, centre) {
  r <- pi / 180
  lam <- xy[, 1L] * r; phi <- xy[, 2L] * r; lam0 <- centre[[1L]] * r; phi0 <- centre[[2L]] * r
  cc <- acos(pmin(1, pmax(-1, sin(phi0) * sin(phi) + cos(phi0) * cos(phi) * cos(lam - lam0))))
  kk <- ifelse(cc < 1e-12, 1, cc / sin(cc))
  cbind(6371 * kk * cos(phi) * sin(lam - lam0),
        6371 * kk * (cos(phi0) * sin(phi) - sin(phi0) * cos(phi) * cos(lam - lam0)))
}
