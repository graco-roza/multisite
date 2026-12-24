#' Estimate a combination budget without fitting MS-GDUM
#'
#' Use two independent uniform pilot draws to estimate the numerical sampling
#' variance of linear environmental position and monotone I-spline spread
#' effects, conditional on the observed sites and the model basis.
#'
#' @inheritParams msgdum
#' @param pilot_sets Number of independent uniform draws in each pilot.
#' @param tolerance Numerical error tolerance. Environmental effects use logit
#'   units. The prediction target uses absolute dissimilarity units.
#' @param target Use `"full"` for the existing full environmental gradients,
#'   `"supported"` for order-specific marginal intervals, or `"prediction"`
#'   for fitted dissimilarity on actual joint configurations.
#' @param support Central probability for the supported gradients. The default
#'   is 0.95. Used only for `target = "supported"`.
#' @param error Use `"maximum"` (default) or `"rms"`. RMS weights the
#'   environmental grid by its empirical distribution and controls the largest
#'   term-level RMS. RMS requires `method = "gaussian"`.
#' @param level Working normal probability level.
#' @param method Use `"pointwise"` (default), `"bonferroni"` or `"gaussian"`.
#'   A vector compares several methods using the same two pilots.
#' @param gaussian_draws Number of coefficient draws for the joint Gaussian
#'   approximation (default 4,096).
#' @param safety Multiplier for the estimated draw count.
#' @param exact_limit Enumerate small combination populations up to this size.
#'   Use zero to evaluate the random-sampling forecast even for small pools.
#' @param n_grid Number of evaluation points per environmental gradient.
#' @returns A `msgdum_information` list with `summary` (the planning decision),
#'   `terms` (effect-specific forecast and conservative spread bounds),
#'   `pilots` (rank, response statistics and conditioning), and `critical`
#'   (critical values by pilot and method). The supported target adds `support`
#'   (intervals in original predictor units). Use [summary()]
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
#' The Bonferroni method adjusts the normal critical value over nonzero spread
#' grid contrasts and the upper endpoint of each linear position effect. The
#' joint Gaussian method draws coefficient errors with the estimated sandwich
#' covariance and takes the quantile of the maximum absolute contrast error.
#' Both methods target the same absolute tolerance across the chosen grid.
#'
#' The supported target estimates marginal intervals from a third, independent
#' uniform draw of combinations. Position uses group means. Environmental
#' spread uses mean pairwise differences on the original predictor scale. The
#' environmental I-splines are functions of site predictor values, so the
#' supported spread curve averages the model's actual aggregated spline
#' basis within bins of raw group spread, then interpolates those summaries.
#' Curves are anchored at the lower interval bound. Geographic spread uses its
#' original I-spline of mean group distance. Marginal intervals give no joint
#' support guarantee. With RMS, quantile-spaced evaluation points approximate
#' equal probability mass, using site values for full-gradient effects and
#' group values for supported effects.
#'
#' The prediction target uses complete predictor rows of independent uniform
#' combinations. It includes the intercept and applies the inverse-logit
#' derivative at the working probability. This common local derivative can
#' miss variation in sensitivity across configurations, particularly near
#' saturation. A maximum controls the evaluated configurations only.
#' The per-effect forecasts use a common scaling factor so that their maximum
#' gives the simultaneous budget. The methods apply to the working distribution
#' and do not provide a guarantee for finite samples.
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
#' parameter uncertainty. Pointwise forecasts do not target the stated
#' probability across all effects. Predictors with insufficient
#' variation, singular designs and constant or boundary responses receive
#' explicit unresolved statuses. No models are fitted.
#' @seealso [msgdum()], [msgdum_effects()], [msgdum_budget()]
#' @examples
#' sim <- simulate_metacommunity(35, 40, seed = 12)
#' info <- msgdum_information(sim$community, sim$environment, order = 3,
#'                            pilot_sets = 512, exact_limit = 0,
#'                            method = c("pointwise", "gaussian"))
#' summary(info)
#' @export
msgdum_information <- function(community, environment, order = 2L,
                               type = c("abundance", "incidence"),
                               coordinates = NULL, lonlat = FALSE, geographic = FALSE,
                               pilot_sets = 4096L, tolerance = .05, level = .95,
                               safety = 2, exact_limit = 10000L, n_grid = 101L,
                               seed = 123L, method = "pointwise",
                               gaussian_draws = 4096L, target = c("full", "supported", "prediction"),
                               support = .95, error = c("maximum", "rms")) {
  started <- proc.time()[["elapsed"]]
  type <- match.arg(type)
  target <- match.arg(target)
  error <- match.arg(error)
  if (target == "supported") {
    .coverage_fraction(support, "support")
    if (support >= 1) stop("`support` must be less than one.", call. = FALSE)
  }
  method <- unique(match.arg(method, c("pointwise", "bonferroni", "gaussian"), several.ok = TRUE))
  if (error == "rms" && !identical(method, "gaussian")) {
    stop("RMS precision requires the Gaussian method.", call. = FALSE)
  }
  if ("gaussian" %in% method) {
    gaussian_draws <- .set_design_integer(gaussian_draws, "gaussian_draws", 128L)
  }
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
  metadata <- list(target = target, error = error,
                   support_level = if (target == "supported") support else NA_real_)
  n <- nrow(x$community)
  total <- round(choose(n, x$order))
  distinct <- vapply(x$environment, function(z) length(unique(z)), integer(1L))
  if (any(distinct < 4L)) {
    terms <- data.frame(
      effect = c(rep(c("position", "spread"), each = ncol(x$environment)),
                 if (geographic) "geographic"),
      predictor = c(rep(names(x$environment), 2L), if (geographic) "distance"),
      pilot_1_sets = NA_real_, pilot_2_sets = NA_real_,
      required_sets = NA_real_, conservative_sets = NA_real_, raw_required_sets = NA_real_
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
    summary <- do.call(rbind, lapply(method, function(m) cbind(result, method = m, metadata)))
    terms <- do.call(rbind, lapply(method, function(m) cbind(terms, method = m)))
    return(structure(list(summary = summary, terms = terms, pilots = data.frame(),
                          critical = data.frame(), support = NULL), class = "msgdum_information"))
  }
  exact_allowed <- total <= exact_limit && total <= .Machine$integer.max %/% x$order
  .coverage_check_size(pilot_sets, x$order)
  distance <- if (geographic) site_distances(x$coordinates, lonlat = lonlat)
  basis <- msgdum_design(x$environment, matrix(seq_len(x$order), nrow = 1L), distance,
                        dist_range = if (geographic) .pair_distance_range(distance))
  design <- function(idx) {
    msgdum_position_design(msgdum_design(x$environment, idx, distance, reference = basis),
                           x$environment, "linear")
  }
  template <- design(matrix(seq_len(x$order), nrow = 1L))
  exact <- exact_allowed && total <= pilot_sets
  draw <- function() {
    ids <- if (exact) list(coverage_enumerate_cpp(n, x$order, total)) else
      replicate(2L, uniform_model_sets_cpp(n, x$order, pilot_sets), simplify = FALSE)
    evaluation_idx <- if (target != "full" || (error == "rms" && geographic)) {
      if (exact) ids[[1L]] else uniform_model_sets_cpp(n, x$order, pilot_sets)
    }
    evaluation <- if (target != "full") design(evaluation_idx)
    contrast <- switch(target,
      full = .information_contrasts(template, n_grid,
                                    environment = if (error == "rms") x$environment,
                                    group_distance = if (!is.null(evaluation_idx) && geographic) {
                                      meanpair_dist_cpp(distance, evaluation_idx)
                                    }),
      supported = .information_supported(evaluation, x$environment, distance,
                                          support, n_grid, error),
      prediction = .information_prediction(evaluation))
    contrast$error <- error

    pilots <- lapply(ids, function(idx) {
      response <- .gdum_group_response(x$community, idx,
                                      if (type == "abundance") "relative" else "total")
      d <- design(idx[response$keep, , drop = FALSE])
      .information_pilot(.position_layout(d, geographic)$X, response$y[response$keep],
                         response$trials[response$keep], contrast)
    })
    for (j in seq_along(pilots)) {
      p <- pilots[[j]]
      p$critical <- if (p$diagnostics$status == "ok") {
        .information_critical(p, contrast, method, level, gaussian_draws)
      } else stats::setNames(rep(NA_real_, length(method)), method)
      pilots[[j]] <- p
    }
    list(pilots = pilots, contrast = contrast)
  }
  result <- if (is.null(seed)) draw() else withr::with_seed(seed, draw())
  pilots <- result$pilots
  contrasts <- result$contrast
  checks <- do.call(rbind, lapply(pilots, `[[`, "diagnostics"))
  checks$pilot <- seq_len(nrow(checks))
  term_identity <- unique(contrasts$grid[c("effect", "predictor")])
  valid <- all(checks$status == "ok")
  critical <- do.call(rbind, lapply(seq_along(pilots), function(j) {
    data.frame(pilot = j, method = method, critical_value = unname(pilots[[j]]$critical))
  }))
  forecast <- lapply(method, function(m) {
    scales <- safety * (critical$critical_value[critical$method == m] / tolerance)^2
    terms <- term_identity
    raw <- Map(function(scale, p) scale * p$variance, scales, pilots)
    required <- lapply(raw, ceiling)
    terms$pilot_1_sets <- if (valid) required[[1L]] else NA_real_
    terms$pilot_2_sets <- if (valid && !exact) required[[2L]] else NA_real_
    terms$required_sets <- if (valid) Reduce(pmax, required) else NA_real_
    terms$raw_required_sets <- if (valid) Reduce(pmax, raw) else NA_real_
    terms$conservative_sets <- if (valid) {
      Reduce(pmax, Map(function(scale, p) ceiling(scale * p$bound), scales, pilots))
    } else NA_real_
    extrapolated <- if (valid && !exact) max(pilot_sets, terms$required_sets) else NA_real_
    enumeration <- valid && exact_allowed && (exact || total <= extrapolated)
    recommended <- if (enumeration) total else extrapolated
    agreement <- if (valid && !exact) {
      r <- vapply(raw, max, numeric(1L))
      if (max(r) == 0) 1 else min(r) / max(r)
    } else NA_real_
    limiting <- if (valid && !exact) {
      i <- which.max(terms$required_sets)
      paste(terms$effect[i], terms$predictor[i])
    } else NA_character_
    result <- data.frame(
      order = x$order, possible = total, recommended_sets = recommended,
      extrapolated_sets = extrapolated, exact = enumeration,
      limiting_effect = limiting, pilot_agreement = agreement,
      condition_number = max(checks$condition_number),
      response_mean = mean(checks$response_mean), response_variance = mean(checks$response_variance),
      sharing_fraction = mean(checks$sharing_fraction), model_fits = 0L,
      status = if (!valid) checks$status[which(checks$status != "ok")[1L]] else
        if (enumeration) "exact" else if (!is.finite(recommended)) "unresolved_forecast" else "extrapolated",
      detail = NA_character_, method = m
    )
    result <- cbind(result, metadata)
    list(summary = result, terms = cbind(terms, method = m))
  })
  elapsed <- unname(proc.time()[["elapsed"]] - started)
  result <- do.call(rbind, lapply(forecast, `[[`, "summary"))
  result$runtime_seconds <- elapsed
  structure(list(summary = result, terms = do.call(rbind, lapply(forecast, `[[`, "terms")),
                 pilots = checks, critical = critical, support = contrasts$support), class = "msgdum_information")
}

#' @export
summary.msgdum_information <- function(object, ...) object$summary

.information_contrasts <- function(design, n_grid, environment = NULL, group_distance = NULL) {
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
    z <- if (is.null(environment)) seq(bounds[1L], bounds[2L], length.out = n_grid) else {
      (stats::quantile(environment[[predictor]], seq(0, 1, length.out = n_grid), names = FALSE) -
         design$basis$center[j]) / design$basis$scale[j]
    }
    original <- z * design$basis$scale[j] + design$basis$center[j]
    position[[j]] <- block("position", predictor, layout$pos[j], matrix(z, ncol = 1L), original)
    cols <- layout$dir[3L * (j - 1L) + seq_len(3L)]
    spread[[j]] <- block("spread", predictor, cols,
                         stats::predict(spline, z)[, seq_len(3L), drop = FALSE], original)
  }
  blocks <- c(position, spread)
  if (layout$distance) {
    z <- if (is.null(group_distance)) seq(0, 1, length.out = n_grid) else {
      (stats::quantile(group_distance, seq(0, 1, length.out = n_grid), names = FALSE) -
        design$dist_range[1L]) / max(diff(design$dist_range), 1e-12)
    }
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
  if (m < 2L || !is.finite(p) || p <= 0 || p >= 1) return(unresolved("unresolved_boundary_response"))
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
  if (isTRUE(contrasts$response_scale)) V <- V * (p * (1 - p))^2
  summarise <- if (identical(contrasts$error, "rms")) mean else max
  coef_sd <- sqrt(pmax(0, diag(V)))
  variance <- vapply(contrasts$blocks, function(b) {
    max(0, summarise(rowSums((b$C %*% V) * b$C)))
  }, numeric(1L))
  bound <- vapply(contrasts$blocks, function(b) {
    sum(apply(abs(b$C[, b$columns, drop = FALSE]), 2L, max) * coef_sd[b$columns])^2
  }, numeric(1L))
  list(diagnostics = diagnostics, variance = variance, bound = bound, covariance = V)
}

.information_critical <- function(pilot, contrasts, methods, level, draws) {
  pointwise <- stats::qnorm((1 + level) / 2)
  critical <- stats::setNames(rep(pointwise, length(methods)), methods)
  if (identical(methods, "pointwise") || max(pilot$variance) <= 0) return(critical)

  rms <- identical(contrasts$error, "rms")
  # A linear effect attains its largest absolute error at the upper endpoint.
  C <- do.call(rbind, lapply(contrasts$blocks, function(b) {
    if (rms || b$grid$effect[1L] == "prediction") return(b$C)
    if (b$grid$effect[1L] == "position") b$C[nrow(b$C), , drop = FALSE] else b$C[-1L, , drop = FALSE]
  }))
  bonferroni <- stats::qnorm((1 - level) / (2 * nrow(C)), lower.tail = FALSE)
  if ("bonferroni" %in% methods) critical[["bonferroni"]] <- bonferroni
  if ("gaussian" %in% methods) {
    eigen_cov <- eigen((pilot$covariance + t(pilot$covariance)) / 2, symmetric = TRUE)
    basis <- sweep(eigen_cov$vectors, 2L, sqrt(pmax(eigen_cov$values, 0)), "*")
    Z <- C %*% basis / sqrt(max(pilot$variance))
    maxima <- numeric(draws)
    ends <- cumsum(vapply(contrasts$blocks, function(b) nrow(b$C), integer(1L)))
    starts <- c(1L, utils::head(ends, -1L) + 1L)
    for (first in seq.int(1L, draws, by = 256L)) {
      rows <- seq.int(first, min(first + 255L, draws))
      G <- matrix(stats::rnorm(ncol(Z) * length(rows)), nrow = ncol(Z))
      value <- Z %*% G
      maxima[rows] <- if (rms) {
        Reduce(pmax, Map(function(a, b) sqrt(colMeans(value[a:b, , drop = FALSE]^2)),
                         starts, ends))
      } else apply(abs(value), 2L, max)
    }
    # Bound simulation noise by the pointwise lower and Bonferroni upper bounds.
    q <- stats::quantile(maxima, probs = level, names = FALSE, type = 8L)
    critical[["gaussian"]] <- if (rms) q else min(bonferroni, max(pointwise, q))
  }
  critical
}
