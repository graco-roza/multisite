#' Estimate a combination budget without fitting MS-GDUM
#'
#' Use two independent uniform pilot draws to estimate the numerical sampling
#' variance of linear environmental position and monotone I-spline spread
#' effects, conditional on the observed sites and the model basis.
#'
#' @inheritParams msgdum
#' @param pilot_sets Number of independent uniform draws in each pilot.
#' @param tolerance Target maximum change on the logit scale.
#' @param level Working normal probability level for each contrast.
#' @param safety Multiplier for the estimated draw count.
#' @param exact_limit Enumerate small combination populations up to this size.
#'   Use zero to evaluate the random-sampling forecast even for small pools.
#' @param n_grid Number of evaluation points per environmental gradient.
#' @returns A `msgdum_information` list with `summary` (the planning decision),
#'   `terms` (effect-specific forecast and conservative spread bounds), and
#'   `pilots` (rank, response statistics and conditioning). Use [summary()]
#'   to retrieve the planning decision.
#' @details
#' A weighted intercept-only working probability is calculated directly from
#' the pilot responses. The expected binomial Hessian at this probability and
#' the empirical covariance of the centred group scores give a sandwich
#' estimate for independent uniform group draws. Trial weights are those used
#' by the additive model. Position contrasts cover the full observed predictor
#' range in native standardised units. Spread contrasts evaluate the original
#' I-splines on a grid, anchored at the lower boundary.
#'
#' The forecast assumes contrast variance declines inversely with the number
#' of draws. It uses the worst contrast and the larger forecast across pilots.
#' The sum of coefficient standard deviations gives a conservative comparison
#' bound for spread. The planning table reports the extrapolation separately
#' from an exact-enumeration alternative where enumeration requires fewer draws
#' and fits within `exact_limit`.
#'
#' This approximation does not account for variation in working probabilities
#' along strong gradients, active coefficient constraints, bias or ecological
#' parameter uncertainty. The normal level is pointwise and does not guarantee
#' the stated probability across all effects. Predictors with insufficient
#' variation, singular designs and constant or boundary responses receive
#' explicit unresolved statuses. No models are fitted.
#' @seealso [msgdum()], [msgdum_effects()], [msgdum_budget()]
#' @examples
#' sim <- simulate_metacommunity(35, 40, seed = 12)
#' info <- msgdum_information(sim$comm, sim$env, order = 3,
#'                            pilot_sets = 512, exact_limit = 0)
#' summary(info)
#' @export
msgdum_information <- function(community, environment, order = 2L,
                               type = c("abundance", "incidence"),
                               coordinates = NULL, lonlat = FALSE, geographic = FALSE,
                               pilot_sets = 4096L, tolerance = .05, level = .95,
                               safety = 2, exact_limit = 10000L, n_grid = 101L,
                               seed = 123L) {
  started <- proc.time()[["elapsed"]]
  type <- match.arg(type)
  .coverage_flag(lonlat, "lonlat")
  .coverage_flag(geographic, "geographic")
  pilot_sets <- .set_design_integer(pilot_sets, "pilot_sets", 2L)
  n_grid <- .set_design_integer(n_grid, "n_grid", 2L)
  exact_limit <- .coverage_scalar(exact_limit, "exact_limit", 0, inclusive = TRUE)
  .coverage_scalar(tolerance, "tolerance", 0)
  .coverage_fraction(level, "level")
  if (level == 1) stop("`level` must be less than one.", call. = FALSE)
  .coverage_scalar(safety, "safety", 0)
  x <- .msgdum_input(community, environment, coordinates, lonlat, geographic,
                     order, "random", pilot_sets, NULL, ridge = 0)
  x$type <- type
  x$position <- "linear"
  n <- nrow(x$community)
  total <- round(choose(n, x$order))
  distinct <- vapply(x$environment, function(z) length(unique(z)), integer(1L))
  if (any(distinct < 4L)) {
    terms <- data.frame(
      effect = c(rep(c("position", "spread"), each = ncol(x$environment)),
                 if (geographic) "geographic"),
      predictor = c(rep(names(x$environment), 2L), if (geographic) "distance"),
      pilot_1_sets = NA_real_, pilot_2_sets = NA_real_,
      required_sets = NA_real_, conservative_sets = NA_real_
    )
    result <- data.frame(
      order = x$order, possible = total, recommended_sets = NA_real_,
      extrapolated_sets = NA_real_, exact = FALSE, limiting_effect = NA_character_,
      pilot_agreement = NA_real_, condition_number = NA_real_, response_mean = NA_real_,
      response_variance = NA_real_, sharing_fraction = NA_real_, model_fits = 0L,
      runtime_seconds = unname(proc.time()[["elapsed"]] - started),
      status = "unresolved_basis",
      detail = paste("Predictors with fewer than four distinct site values:",
                     paste(names(distinct)[distinct < 4L], collapse = ", "))
    )
    return(structure(list(summary = result, terms = terms, pilots = data.frame()),
                     class = "msgdum_information"))
  }
  exact_allowed <- total <= exact_limit && total <= .Machine$integer.max %/% x$order
  .coverage_check_size(pilot_sets, x$order)
  distance <- if (geographic) coords_dist(x$coordinates, lonlat = lonlat)
  basis <- msgdum_design(x$environment, matrix(seq_len(x$order), nrow = 1L), distance,
                        dist_range = if (geographic) .pair_distance_range(distance))
  design <- function(idx) {
    msgdum_position_design(msgdum_design(x$environment, idx, distance, ref = basis),
                           x$environment, "linear")
  }
  template <- design(matrix(seq_len(x$order), nrow = 1L))
  contrasts <- .information_contrasts(template, n_grid)
  exact <- exact_allowed && total <= pilot_sets
  draw <- function() {
    ids <- if (exact) list(coverage_enumerate_cpp(n, x$order, total)) else
      replicate(2L, uniform_model_sets_cpp(n, x$order, pilot_sets), simplify = FALSE)
    lapply(ids, function(idx) {
      response <- .gdum_group_response(x$community, idx,
                                      if (type == "abundance") "relative" else "total")
      d <- design(idx[response$keep, , drop = FALSE])
      .information_pilot(.position_layout(d, geographic)$X, response$y[response$keep],
                         response$trials[response$keep], contrasts)
    })
  }
  pilots <- if (is.null(seed)) draw() else withr::with_seed(seed, draw())
  checks <- do.call(rbind, lapply(pilots, `[[`, "diagnostics"))
  checks$pilot <- seq_len(nrow(checks))
  term_identity <- unique(contrasts$grid[c("effect", "predictor")])
  valid <- all(checks$status == "ok")
  scale <- safety * (stats::qnorm((1 + level) / 2) / tolerance)^2
  term_identity$pilot_1_sets <- if (valid) ceiling(scale * pilots[[1L]]$variance) else NA_real_
  term_identity$pilot_2_sets <- if (valid && !exact) ceiling(scale * pilots[[2L]]$variance) else NA_real_
  term_identity$required_sets <- if (valid) {
    ceiling(scale * Reduce(pmax, lapply(pilots, `[[`, "variance")))
  } else NA_real_
  term_identity$conservative_sets <- if (valid) {
    ceiling(scale * Reduce(pmax, lapply(pilots, `[[`, "bound")))
  } else NA_real_
  extrapolated <- if (valid && !exact) max(pilot_sets, term_identity$required_sets) else NA_real_
  enumeration <- valid && exact_allowed && (exact || total <= extrapolated)
  recommended <- if (enumeration) total else extrapolated
  agreement <- if (valid && !exact) {
    r <- vapply(pilots, function(p) max(p$variance), numeric(1L))
    if (max(r) == 0) 1 else min(r) / max(r)
  } else NA_real_
  limiting <- if (valid && !exact) {
    i <- which.max(term_identity$required_sets)
    paste(term_identity$effect[i], term_identity$predictor[i])
  } else NA_character_
  result <- data.frame(
    order = x$order, possible = total, recommended_sets = recommended,
    extrapolated_sets = extrapolated, exact = enumeration,
    limiting_effect = limiting, pilot_agreement = agreement,
    condition_number = max(checks$condition_number),
    response_mean = mean(checks$response_mean), response_variance = mean(checks$response_variance),
    sharing_fraction = mean(checks$sharing_fraction), model_fits = 0L,
    runtime_seconds = unname(proc.time()[["elapsed"]] - started),
    status = if (!valid) checks$status[which(checks$status != "ok")[1L]] else
      if (enumeration) "exact" else if (!is.finite(recommended)) "unresolved_forecast" else "extrapolated",
    detail = NA_character_
  )
  structure(list(summary = result, terms = term_identity, pilots = checks),
            class = "msgdum_information")
}

#' @export
summary.msgdum_information <- function(object, ...) object$summary

.information_contrasts <- function(design, n_grid) {
  layout <- .position_layout(design, TRUE)
  n <- ncol(layout$X)
  position <- spread <- vector("list", length(design$vars))
  block <- function(effect, predictor, columns, basis, gradient) {
    C <- matrix(0, nrow(basis), n, dimnames = list(NULL, colnames(layout$X)))
    C[, columns] <- sweep(basis, 2L, basis[1L, ], "-")
    list(C = C, grid = data.frame(effect = effect, predictor = predictor, gradient = gradient),
         columns = columns)
  }
  for (j in seq_along(design$vars)) {
    predictor <- design$vars[j]
    spline <- design$basis$splines[[j]]
    bounds <- attr(spline, "Boundary.knots")
    z <- seq(bounds[1L], bounds[2L], length.out = n_grid)
    original <- z * design$basis$scale[j] + design$basis$center[j]
    position[[j]] <- block("position", predictor, layout$pos[j], matrix(z, ncol = 1L), original)
    cols <- layout$dir[3L * (j - 1L) + seq_len(3L)]
    spread[[j]] <- block("spread", predictor, cols,
                         stats::predict(spline, z)[, seq_len(3L), drop = FALSE], original)
  }
  blocks <- c(position, spread)
  if (layout$distance) {
    z <- seq(0, 1, length.out = n_grid)
    blocks[[length(blocks) + 1L]] <- block(
      "geographic", "distance", utils::tail(layout$dir, 3L),
      stats::predict(design$dist_basis, z)[, seq_len(3L), drop = FALSE],
      design$dist_range[1L] + z * diff(design$dist_range)
    )
  }
  list(blocks = blocks, matrix = do.call(rbind, lapply(blocks, `[[`, "C")),
       grid = do.call(rbind, lapply(blocks, `[[`, "grid")))
}

.information_pilot <- function(X, y, trials, contrasts, working = NULL) {
  m <- length(y)
  w <- trials / mean(trials)
  p <- stats::weighted.mean(y, w)
  diagnostics <- data.frame(sets = m, columns = ncol(X), rank = NA_integer_,
                            condition_number = NA_real_, response_mean = p,
                            response_variance = stats::var(y), sharing_fraction = mean(y < 1),
                            status = "ok")
  unresolved <- function(status) {
    diagnostics$status <- status
    list(diagnostics = diagnostics)
  }
  if (!is.finite(p) || p <= 0 || p >= 1) return(unresolved("unresolved_boundary_response"))
  if (diff(range(y)) == 0) return(unresolved("unresolved_constant_response"))
  norms <- sqrt(colMeans(X^2 * w))
  if (m <= ncol(X) || any(!is.finite(norms) | norms <= 0)) {
    return(unresolved("unresolved_rank"))
  }
  # A nonconstant working vector is used only by the simulation check.
  if (is.null(working)) working <- p
  curvature <- w * working * (1 - working)
  Z <- sweep(X, 2L, norms, "/")
  H <- crossprod(Z, Z * curvature) / m
  diagnostics$condition_number <- kappa(H, exact = TRUE)
  diagnostics$rank <- qr(Z * sqrt(curvature), tol = sqrt(.Machine$double.eps))$rank
  if (diagnostics$rank < ncol(Z) ||
      !is.finite(diagnostics$condition_number) ||
      diagnostics$condition_number > 1 / .Machine$double.eps) {
    return(unresolved("unresolved_rank"))
  }
  R <- tryCatch(chol(H), error = function(e) NULL)
  if (is.null(R)) return(unresolved("unresolved_rank"))
  H_inverse <- chol2inv(R)
  score_cov <- stats::cov(Z * (w * (y - working)))
  V <- H_inverse %*% score_cov %*% H_inverse / outer(norms, norms)
  if (any(!is.finite(V))) return(unresolved("unresolved_covariance"))
  variance <- bound <- numeric(length(contrasts$blocks))
  coef_sd <- sqrt(pmax(0, diag(V)))
  for (j in seq_along(contrasts$blocks)) {
    b <- contrasts$blocks[[j]]
    variance[j] <- max(0, rowSums((b$C %*% V) * b$C))
    bound[j] <- sum(apply(abs(b$C[, b$columns, drop = FALSE]), 2L, max) *
                      coef_sd[b$columns])^2
  }
  list(diagnostics = diagnostics, variance = variance, bound = bound)
}
