# The same normalised columns, penalty, link, constraints and optimiser as
# multisite:::.variant_solution, with blockwise design assembly and in-place
# scaling so that additional full-size dense matrices are unnecessary.
memory_safe_fit <- function(sets, common, previous) {
  timed <- proc.time()[["elapsed"]]
  num_rows <- nrow(sets)
  y <- numeric(num_rows)
  for (from in seq.int(1L, num_rows, by = 25000L)) {
    rows <- seq.int(from, min(num_rows, from + 24999L))
    groups <- sets[rows, , drop = FALSE]
    y[rows] <- get_response(epa$community, groups, epa$type)[, "total"]
    base <- suppressWarnings(multisite::msgdum_design(environment, groups,
      dist_matrix = distance, dist_range = range(pair_distances),
      ref = if (from == 1L) NULL else reference_design))
    local_design <- multisite::msgdum_position_design(base, environment, "nonlinear")
    layout <- multisite:::.position_layout(local_design, TRUE)
    if (from == 1L) {
      reference_design <- base[c("environment_basis", "dist_basis", "dist_range")]
      penalties <- multisite:::.position_penalties(local_design, layout, c(ridge = .001))
      constrained <- layout$dir
      columns <- colnames(layout$X)
      X <- matrix(0, num_rows, ncol(layout$X))
    }
    X[rows, ] <- layout$X
  }
  rm(layout, base, local_design)
  w <- rep(1 / num_rows, num_rows)
  mu <- min(max(sum(w * y), 1e-10), 1 - 1e-10)
  column_center <- numeric(ncol(X))
  column_scale <- rep(1, ncol(X))
  for (column in seq.int(2L, ncol(X))) {
    v <- X[, column]
    column_center[column] <- sum(v * w)
    v <- v - column_center[column]
    sd <- sqrt(sum(v^2 * w))
    if (is.finite(sd) && sd >= 1e-12) column_scale[column] <- sd
    X[, column] <- v / column_scale[column]
  }
  P <- penalties / outer(column_scale, column_scale)
  evaluate_eta <- function(b) drop(X %*% b)
  objective <- function(b) {
    eta <- evaluate_eta(b)
    sum(w * (multisite:::.softplus(eta) - y * eta)) +
      drop(crossprod(b, P %*% b)) / 2
  }
  gradient <- function(b) {
    drop(crossprod(X, w * (stats::plogis(evaluate_eta(b)) - y)) + P %*% b)
  }
  lower <- rep(-Inf, ncol(X))
  lower[constrained] <- 0
  initial <- if (is.null(previous)) c(stats::qlogis(mu), rep(0, ncol(X) - 1L)) else {
    c(sum(previous * c(1, column_center[-1L])), previous[-1L] * column_scale[-1L])
  }
  fit <- stats::optim(pmax(initial, lower), objective, gradient, method = "L-BFGS-B",
    lower = lower, control = list(maxit = 1200L, factr = 1e3, pgtol = 1e-9))
  g <- gradient(fit$par)
  active <- is.finite(lower) & fit$par <= lower + 1e-8
  g[active] <- pmin(g[active], 0)
  coefficients <- fit$par / column_scale
  coefficients[1L] <- coefficients[1L] - sum(column_center * coefficients)
  predicted <- stats::plogis(evaluate_eta(fit$par))
  score <- function(observed, prediction, null) {
    weights <- rep(1 / length(observed), length(observed))
    denominator <- multisite:::.binom_dev(observed, rep(null, length(observed)), weights)
    if (denominator > 1e-15) {
      1 - multisite:::.binom_dev(observed, prediction, weights) / denominator
    } else NA_real_
  }
  fixed <- seq_len(common)
  list(fit = list(coef = setNames(coefficients, columns),
    converged = fit$convergence == 0L && max(abs(g)) <= 1e-5),
    in_sample = score(y, predicted, mu),
    common = score(y[fixed], predicted[fixed], mean(y[fixed])),
    seconds = proc.time()[["elapsed"]] - timed)
}
