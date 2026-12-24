#' Relative-abundance components for multisite GDUM
#'
#' Occupancy sums mean site proportions for taxa absent from any member of
#' the set. Heterogeneity sums mean minus minimum proportions among taxa
#' present throughout. Both use the original site total as denominator.
#' @param community Nonnegative sites-by-species matrix with positive row totals.
#' @param idx Integer matrix of distinct site indices, one set per row.
#' @return A response matrix with `total`, `occupancy` and `heterogeneity`
#'   columns and the original set indices. Independent component sums are
#'   checked to within `1e-10` before closing the partition.
#' @export
#'
#' @section Assumptions and limitations:
#'   For a set with species proportions q, total is one minus the sum of species-wise minima. The occupancy-associated part sums species means for taxa with zero minimum. The abundance-heterogeneity part sums mean minus minimum for the remaining taxa. Both components are descriptive.
#' @references
#'   Graco-Roza, C. Manuscript in preparation on multisite community composition. See [multisite::multisite-package] for the package citation.
#' @examples
#' x <- cbind(diatom = c(5, 2, 1, 4, 3, 5), green = c(0, 3, 0, 1, 2, 0),
#'            flagellate = c(2, 0, 3, 0, 1, 2))
#' idx <- sample_sets(nrow(x), 2)
#' head(msgdum_component_response(x, idx))
msgdum_component_response <- function(community, idx) {
  if (anyNA(community)) stop("Supply complete community observations.")
  q <- .conditional_community(community, relative = TRUE)
  idx <- .species_indices(idx, nrow(q))
  storage.mode(idx) <- "integer"
  parts <- .relative_partition(q, idx)
  structure(cbind(total = 1 - parts[, "C"], occupancy = parts[, "O"],
    heterogeneity = parts[, "H"]), sets = idx, class = c("ugdm_component_response", "matrix", "array"))
}

.relative_partition <- function(q, idx, weights = NULL) {
  parts <- relative_partition_cpp(q, idx)
  closed <- .close_composition(parts[, 1L], parts[, 2L], parts[, 3L])
  if (is.null(weights)) return(closed)
  means <- colSums(parts * (weights / sum(weights)))
  .close_composition(means[[1L]], means[[2L]], means[[3L]])
}

.close_composition <- function(C, O, H) {
  tolerance <- 1e-10
  parts <- cbind(C, O, H)
  residual <- 1 - (C + H)
  if (any(!is.finite(parts)) || any(parts < -tolerance) ||
      any(abs(rowSums(parts) - 1) > tolerance) || any(residual < -tolerance)) {
    stop("Compositional partition contains invalid components or fails closure within 1e-10.",
         call. = FALSE)
  }
  # Remove only boundary drift, preserving the shared fraction wherever possible.
  C <- pmin(1, pmax(0, C))
  H <- pmin(1 - C, pmax(0, H))
  cbind(C = C, O = pmax(0, 1 - (C + H)), H = H)
}

#' Design for component-specific multisite GDUM
#'
#' Uses the spread and position bases of [msgdum_position_design()]. The additive
#' I-splines can already produce different effects for the same raw spread
#' at different positions; position terms are an addition to, not a
#' replacement of, the spread curves.
#' @param environment Numeric environmental data, one row per site.
#' @param idx Site index matrix as in [msgdum_component_response()].
#' @param model Spread alone, or spread with additive position.
#'   Defaults to the reference model if supplied.
#' @param coordinates Optional site coordinates for a geographic distance term.
#' @param reference Optional training design or component fit. Reuses its basis.
#' @param lonlat Use great-circle distance for longitude and latitude.
#' @param position Linear or nonlinear environmental position. Defaults to the
#'   reference position if supplied.
#' @return A component design containing the position-model basis, set
#'   indices, predictor-wise `raw_position` and `raw_spread` matrices, and a
#'   `reference` with the training basis and distance scales.
#' @export
#'
#' @section Assumptions and limitations:
#'   Keep the site indexing, predictor definitions and geographic terms consistent. Evaluate on a design built from the training reference.
#' @references
#'   Hernández-Carrasco, D. et al. (2026). Accounting for the influence of community turnover along environmental gradients on compositional uniqueness. *Ecology Letters* 29, e70338. \doi{10.1111/ele.70338}.
#' @examples
#' i <- seq_len(24)
#' env <- data.frame(pH = 5 + i / 10)
#' x <- cbind(diatom = 1 + i %% 7, green = pmax(i %% 6 - 1, 0),
#'            flagellate = pmax(3 - i %% 8, 0))
#' idx <- sample_sets(nrow(x), 2, n_sets = 100, seed = 12)
#' d <- msgdum_component_design(env, idx)
#' r <- msgdum_component_response(x, idx)
#' head(d$raw_position)
msgdum_component_design <- function(environment, idx,
    model = c("additive", "spread_only"), coordinates = NULL,
    reference = NULL, lonlat = FALSE, position = c("linear", "nonlinear")) {
  if (!is.null(reference) && !inherits(reference, c("ugdm_component_fit", "ugdm_component_design"))) {
    stop("Supply a component training design or fit as reference.")
  }
  if (missing(model) && !is.null(reference)) model <- reference$model
  if (missing(position) && !is.null(reference)) position <- reference$position
  model <- match.arg(model)
  position <- match.arg(position)
  idx <- .species_indices(idx, nrow(environment))
  storage.mode(idx) <- "integer"
  env <- as.data.frame(environment)
  if (!ncol(env) || anyDuplicated(names(env))) stop("Provide uniquely named environmental predictors.")
  distance <- if (!is.null(coordinates)) {
    xy <- as.matrix(coordinates)
    if (!identical(dim(xy), c(nrow(env), 2L)) || !is.numeric(xy) || any(!is.finite(xy))) {
      stop("Supply two finite coordinate columns in site order.")
    }
    site_distances(xy, lonlat)
  }
  if (!is.null(reference) && xor(is.null(distance), is.null(reference$reference$dist_basis))) {
    stop("Training and evaluation must use the same geographic terms.")
  }
  base <- msgdum_design(env, idx, dist_matrix = distance, reference = reference$reference,
    dist_range = if (!is.null(distance)) .pair_distance_range(distance))
  design <- msgdum_position_design(base, env, position)
  design$model <- model
  design$reference <- base[c("environment_basis", "dist_basis", "dist_range")]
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
  width <- length(a$pos) %/% length(design$vars)
  groups <- lapply(seq_along(design$vars), function(j) {
    direction <- list(spread = a$dir[3L * (j - 1L) + seq_len(3L)])
    if (design$model != "spread_only") direction$position <- a$pos[width * (j - 1L) + seq_len(width)]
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

.component_parts <- c("total", "occupancy", "heterogeneity")

.component_equations <- function(architecture) {
  if (architecture == "coherent") c("total", "share") else .component_parts
}

.component_fits <- function(X, P, y, w, architecture, bounded, start = NULL,
                            equations = .component_equations(architecture)) {
  total <- y[, "total"]
  means <- stats::setNames(colSums(y * (w / sum(w))), colnames(y))
  solve <- function(y, weights, bound, name) {
    initial <- if (is.null(start)) NULL else start[[name]]$coef
    a <- .variant_solution(X, y, weights, P, bound, initial)
    if (!a$converged && !is.null(initial)) a <- .variant_solution(X, y, weights, P, bound)
    a$constant_value <- if (isTRUE(a$constant)) y[which(weights > 0)[1L]] else NA_real_
    a
  }
  share <- function() {
    w2 <- w * total
    if (!any(w2 > 0)) {
      return(list(coef = rep(0, ncol(X)), constant_value = .5, converged = TRUE, constant = TRUE,
                  projected_gradient = 0))
    }
    proportion <- y[, "heterogeneity"] / ifelse(total > 0, total, 1)
    solve(pmin(1, proportion), w2, integer(), "share")
  }
  out <- lapply(stats::setNames(equations, equations), function(name) switch(name,
    total = solve(total, w, bounded, "total"), share = share(),
    solve(y[, name], w, integer(), name)))
  attr(out, "share_identified") <- architecture == "coherent" && means["total"] > 0
  out
}

# Fit the named equations again with the settings of a fitted component model.
.component_refit <- function(design, response, engine, equations, sampling_weights = NULL, start = NULL) {
  problem <- .component_problem(design, engine$ridge)
  A <- engine$transform
  w <- .model_weights(nrow(response), sampling_weights = sampling_weights)
  w <- w / max(w)
  fits <- .component_fits(problem$X %*% A, crossprod(A, problem$P %*% A), response, w,
    engine$architecture, which(engine$keep %in% engine$direction), start, equations)
  list(fits = fits, X = problem$X, weights = w)
}

# One equation for each part. A coherent model has no equations of its own for
# occupancy and heterogeneity, so they are fitted to the same combinations.
.component_part_fits <- function(model) {
  engine <- model$engine
  missing <- setdiff(.component_parts, names(engine$fits))
  if (!length(missing)) return(engine$fits)
  added <- .component_refit(model$training$design, model$training$response, engine, missing,
                            model$training$weights)$fits
  c(engine$fits, added)[c(names(engine$fits), missing)]
}

# Term variances of the equation of each part, in one named vector.
.component_term_variances <- function(design, response, fits, engine, w, X = NULL) {
  fit <- list(vars = design$vars, position = design$position, has_distance = !is.null(design$geo),
              nd = ncol(design$dir) + if (is.null(design$geo)) 0L else ncol(design$geo))
  if (is.null(X)) X <- .position_layout(design, fit$has_distance)$X
  unlist(lapply(.component_parts, function(part) {
    fit$coef <- drop(engine$transform %*% fits[[part]]$coef)
    v <- .gdum_term_variances(design, fit, response[, part], w, X)
    stats::setNames(v, paste(part, names(v), sep = "|"))
  }))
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
#' @param design Component design from [msgdum_component_design()].
#' @param response Aligned component response from [msgdum_component_response()].
#' @param architecture Fit independent marginal regressions or a coherent model.
#' @param ridge Optional main-effect ridge penalty. Defaults to 0 (no penalty).
#' @param monotone_total Constrain the total model's directional coefficients.
#' @param sampling_weights Optional uniform-target importance weights.
#' @return A component fit with the fitted stages (`fits`), response
#'   predictions, convergence flags, and the training reference needed by
#'   [msgdum_predict_components()] and [msgdum_component_importance()].
#' @export
#'
#' @section Assumptions and limitations:
#'   If T is the predicted total and S is the predicted heterogeneity share, coherent predictions are H = T S and O = T (1 - S). Independent marginals can have nonzero closure error. Inspect stage convergence and held-out skill.
#' @references
#'   Hernández-Carrasco, D. et al. (2026). Accounting for the influence of community turnover along environmental gradients on compositional uniqueness. *Ecology Letters* 29, e70338. \doi{10.1111/ele.70338}.
#' @examples
#' i <- seq_len(24)
#' env <- data.frame(pH = 5 + i / 10)
#' x <- cbind(diatom = 1 + i %% 7, green = pmax(i %% 6 - 1, 0),
#'            flagellate = pmax(3 - i %% 8, 0))
#' idx <- sample_sets(nrow(x), 2, n_sets = 100, seed = 12)
#' d <- msgdum_component_design(env, idx)
#' r <- msgdum_component_response(x, idx)
#' fit <- msgdum_fit_components(d, r)
#' fit$converged
msgdum_fit_components <- function(design, response, architecture = c("coherent", "independent"),
    ridge = 0, monotone_total = TRUE, sampling_weights = NULL) {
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
  structure(list(model = design$model, position = design$position, architecture = architecture, fits = fits,
    keep = keep, transform = A, ridge = ridge,
    direction = if (monotone_total) direction else integer(), weights = w,
    reference = design$reference, order = design$order, vars = design$vars,
    sets = design$idx, share_trials = if (architecture == "coherent") response[, "total"],
    converged = all(vapply(fits, function(f) f$converged, logical(1L))),
    share_identified = attr(fits, "share_identified"), support = .component_support_reference(design, w)),
    class = "ugdm_component_fit")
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
      design$model != fit$model || !identical(design$position, fit$position) || design$order != fit$order || !identical(design$vars, fit$vars) ||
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
#' @param ... Support settings for [msgdum_component_support()].
#' @return A data frame with predicted shared composition, total dissimilarity,
#'   occupancy, heterogeneity and the signed component closure error.
#' @export
#'
#' @section Assumptions and limitations:
#'   The support mask uses marginal spread-position cells by predictor and does not guarantee joint multivariate support. Independent fits can yield nonzero closure error.
#' @references
#'   Hernández-Carrasco, D. et al. (2026). Accounting for the influence of community turnover along environmental gradients on compositional uniqueness. *Ecology Letters* 29, e70338. \doi{10.1111/ele.70338}.
#' @examples
#' i <- seq_len(24)
#' env <- data.frame(pH = 5 + i / 10)
#' x <- cbind(diatom = 1 + i %% 7, green = pmax(i %% 6 - 1, 0),
#'            flagellate = pmax(3 - i %% 8, 0))
#' idx <- sample_sets(nrow(x), 2, n_sets = 100, seed = 12)
#' d <- msgdum_component_design(env, idx)
#' r <- msgdum_component_response(x, idx)
#' fit <- msgdum_fit_components(d, r)
#' head(msgdum_predict_components(fit, d))
msgdum_predict_components <- function(fit, design, mask = FALSE, ...) {
  out <- .component_values(fit$fits, .component_prediction_matrix(fit, design), fit$architecture)
  if (isTRUE(mask)) out[!msgdum_component_support(fit, design, ...)$supported, ] <- NA_real_
  out
}
