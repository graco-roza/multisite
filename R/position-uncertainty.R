# Uncertainty of position effects without refitting.
#
# A fitted coefficient is an average over overlapping combinations. To first
# order its error is the mean of the influences psi_S of the combinations. With
# T_i the mean influence of the combinations that contain site i, the variance
# due to sites is k^2 / n ((n - 1) / (n - k))^2 Var(T_i) (Hoeffding projection
# for combinations of distinct sites). Two corrections concern sampled
# combinations. The noise in T_i is subtracted, and the variance of the overall
# mean, sum(psi^2) / m^2, is added. Spread coefficients at zero are kept there.
.position_covariance <- function(model) {
  design <- model$training$design
  component <- .gdum_is_component(model)
  weights <- model$training$weights
  weights <- weights / mean(weights)
  layout <- .position_layout(design, if (component) !is.null(design$geo) else model$engine$has_distance)
  idx <- design$idx
  n <- nrow(model$settings$community)
  k <- ncol(idx)
  exact <- nrow(idx) == round(choose(n, k)) && all(weights == weights[1L]) && !anyDuplicated(idx)
  equations <- if (component) {
    y <- model$training$response
    total <- y[, "total"]
    lapply(stats::setNames(nm = names(model$engine$fits)), function(e) {
      list(coef = drop(model$engine$transform %*% model$engine$fits[[e]]$coef),
           y = if (e == "share") y[, "heterogeneity"] / ifelse(total > 0, total, 1) else y[, e],
           weights = weights * if (e == "share") total else 1, bounded = e == "total")
    })
  } else {
    trials <- model$training$trials
    list(total = list(coef = unname(model$engine$coef), y = as.numeric(model$training$response),
                      weights = weights * if (is.null(trials)) 1 else trials, bounded = TRUE))
  }
  lapply(equations, function(e) {
    free <- seq_len(ncol(layout$X))
    if (e$bounded) free <- setdiff(free, layout$dir[e$coef[layout$dir] <= 1e-10])
    psi <- .combination_influence(layout$X[, free, drop = FALSE], e$y, e$weights, e$coef[free])
    V <- if (is.null(psi) || n <= k) matrix(NA_real_, length(layout$pos), length(layout$pos)) else
      .projection_covariance(psi[, match(layout$pos, free), drop = FALSE], idx, weights, n, exact)
    dimnames(V) <- rep(list(colnames(layout$X)[layout$pos]), 2L)
    list(estimate = stats::setNames(e$coef[layout$pos], colnames(V)), covariance = V)
  })
}

.combination_influence <- function(X, y, w, b) {
  mu <- stats::plogis(drop(X %*% b))
  information <- crossprod(X, X * (w * mu * (1 - mu))) / nrow(X)
  inverse <- tryCatch(solve(information), error = function(e) NULL)
  if (is.null(inverse)) return(NULL)
  (X * (w * (y - mu))) %*% inverse
}

.projection_covariance <- function(psi, idx, weights, n, exact) {
  m <- nrow(idx)
  k <- ncol(idx)
  p <- ncol(psi)
  site <- as.vector(idx)
  rows <- rep(seq_len(m), k)
  used <- sort(unique(site))
  sums <- rowsum(psi[rows, , drop = FALSE], site)
  size <- drop(rowsum(weights[rows], site))
  T <- sums / size
  V <- crossprod(T) / length(used)
  if (!exact) {
    # psi already contains the sampling weight, so its mean at a site is T.
    noise <- matrix(0, p, p)
    for (a in seq_len(p)) for (b in seq_len(a)) {
      at <- match(site, used)
      residual <- (psi[rows, a] - weights[rows] * T[at, a]) * (psi[rows, b] - weights[rows] * T[at, b])
      noise[a, b] <- noise[b, a] <- mean(drop(rowsum(residual, site)) / size^2)
    }
    V <- V - noise
  }
  # Removing the noise can leave small negative variances.
  e <- eigen(V, symmetric = TRUE)
  V <- e$vectors %*% (pmax(e$values, 0) * t(e$vectors))
  V <- V * k^2 / n * ((n - 1) / (n - k))^2
  if (exact) V else V + crossprod(psi) / m^2
}
