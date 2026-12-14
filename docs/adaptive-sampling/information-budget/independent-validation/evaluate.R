validation_auc_curves <- function(audit, environment, distance, intervals, error, ms, n_grid = 101L) {
  l <- ms$.position_layout(audit, TRUE)
  raw <- ms$.information_support_space(audit, environment, distance)
  lapply(seq_len(nrow(intervals)), function(j) {
    s <- intervals[j, ]
    v <- match(s$predictor, audit$vars)
    x <- if (s$effect == "geographic") raw[, ncol(raw)] else
      raw[, 2L * v - as.integer(s$effect == "position")]
    inside <- x >= s$lower & x <= s$upper
    interval <- c(s$lower, s$upper)
    grid <- seq(s$lower, s$upper, length.out = n_grid)
    if (error == "rms" && any(inside)) {
      grid <- c(s$lower, stats::quantile(x[inside], (seq_len(n_grid) - .5) / n_grid, names = FALSE))
    }
    if (s$effect == "position") {
      columns <- l$pos[v]
      B <- matrix(grid / audit$basis$scale[v], ncol = 1L)
    } else if (s$effect == "geographic") {
      columns <- tail(l$dir, 3L)
      z <- (grid - audit$dist_range[1L]) / max(diff(audit$dist_range), 1e-12)
      B <- stats::predict(audit$dist_basis, pmax(0, pmin(1, z)))[, 1:3, drop = FALSE]
    } else {
      columns <- l$dir[3L * (v - 1L) + 1:3]
      B <- ms$.information_spread_summary(x, l$X[, columns, drop = FALSE], grid, interval, bins = n_grid)
    }
    list(B = sweep(B, 2L, B[1L, ], "-"), columns = columns, effect = s$effect,
         predictor = s$predictor, grid = grid, realised_mass = mean(inside))
  })
}

predictor_contribution <- function(X, layout, vars, B) {
  columns <- lapply(seq_along(vars), function(j) {
    c(layout$pos[j], layout$dir[3L * (j - 1L) + seq_len(3L)])
  })
  if (layout$distance) {
    vars <- c(vars, "distance")
    columns <- c(columns, list(tail(layout$dir, 3L)))
  }
  sd <- vapply(columns, function(j) stats::sd(drop(X[, j, drop = FALSE] %*% B[j])), numeric(1L))
  share <- if (sum(sd) > 0) sd / sum(sd) else rep(0, length(sd))
  data.frame(predictor = vars, contribution_sd = sd, contribution_share = share)
}

effect_metrics <- function(full, beta, coefficients, epsilon = .05) {
  direction <- function(x) if (abs(x) <= epsilon) "negligible" else if (x > 0) "positive" else "negative"
  do.call(rbind, lapply(full$blocks, function(term) {
    ref <- drop(term$C %*% beta)
    fit <- drop(term$C %*% coefficients)
    ref_height <- diff(range(ref))
    fit_height <- diff(range(fit))
    position <- term$grid$effect[1L] == "position"
    data.frame(effect = term$grid$effect[1L], predictor = term$grid$predictor[1L],
      reference_height = ref_height, fitted_height = fit_height,
      magnitude_error = abs(fit_height - ref_height),
      reference_meaningful = ref_height > epsilon, fitted_meaningful = fit_height > epsilon,
      reference_direction = if (position) direction(tail(ref, 1L)) else NA_character_,
      fitted_direction = if (position) direction(tail(fit, 1L)) else NA_character_,
      full_max_error = max(abs(fit - ref)), full_RMSE = sqrt(mean((fit - ref)^2)))
  }))
}

importance_metrics <- function(ref, fit, epsilon = .05) {
  named <- cbind(ref, fitted_sd = fit$contribution_sd, fitted_share = fit$contribution_share)
  names(named)[2:3] <- c("reference_sd", "reference_share")
  named$reference_meaningful <- named$reference_sd > epsilon
  named$fitted_meaningful <- named$fitted_sd > epsilon
  ref_margin <- outer(named$reference_sd, named$reference_sd, "-")
  fit_margin <- outer(named$fitted_sd, named$fitted_sd, "-")
  pairs <- upper.tri(ref_margin) & abs(ref_margin) > epsilon &
    outer(named$reference_meaningful, named$reference_meaningful, "|")
  list(terms = named, pairs = sum(pairs),
       rank_agreement = if (any(pairs)) mean(sign(ref_margin[pairs]) == sign(fit_margin[pairs])) else NA_real_)
}
