.information_support_space <- function(design, environment, distance) {
  .coverage_space(as.matrix(environment), design$idx, distance, geo_scale = c(0, 1))
}

.information_supported <- function(design, environment, distance, support, n_grid, error) {
  layout <- .position_layout(design, TRUE)
  space <- .information_support_space(design, environment, distance)
  probability <- seq((1 - support) / 2, (1 + support) / 2, length.out = n_grid)
  block <- function(effect, predictor, columns, raw, basis_at) {
    quantiles <- stats::quantile(raw, probability, names = FALSE)
    interval <- range(quantiles)
    gradient <- if (error == "rms") quantiles else seq(interval[1L], interval[2L], length.out = n_grid)
    B <- basis_at(gradient, interval)
    C <- matrix(0, n_grid, ncol(layout$X), dimnames = list(NULL, colnames(layout$X)))
    C[, columns] <- sweep(B, 2L, B[1L, ], "-")
    list(C = C, columns = columns, grid = data.frame(effect = effect, predictor = predictor,
         gradient = gradient), interval = data.frame(effect = effect, predictor = predictor,
           lower = interval[1L], upper = interval[2L]))
  }
  position <- spread <- vector("list", length(design$vars))
  for (j in seq_along(design$vars)) {
    predictor <- design$vars[j]
    position[[j]] <- block("position", predictor, layout$pos[j], space[, 2L * j - 1L],
                           function(z, interval) matrix(z / design$basis$scale[j], ncol = 1L))
    cols <- layout$dir[3L * (j - 1L) + seq_len(3L)]
    raw <- space[, 2L * j]
    spread[[j]] <- block("spread", predictor, cols, raw, function(z, interval) {
      .information_spread_summary(raw, layout$X[, cols, drop = FALSE], z, interval)
    })
  }
  blocks <- c(position, spread)
  if (layout$distance) {
    blocks[[length(blocks) + 1L]] <- block(
      "geographic", "distance", utils::tail(layout$dir, 3L), space[, ncol(space)],
      function(z, interval) {
        scaled <- (z - design$dist_range[1L]) / max(diff(design$dist_range), 1e-12)
        stats::predict(design$dist_basis, pmax(0, pmin(1, scaled)))[, seq_len(3L), drop = FALSE]
      }
    )
  }
  list(blocks = blocks, matrix = do.call(rbind, lapply(blocks, `[[`, "C")),
       grid = do.call(rbind, lapply(blocks, `[[`, "grid")),
       support = do.call(rbind, lapply(blocks, `[[`, "interval")))
}

.information_spread_summary <- function(spread, basis, grid, interval, bins = length(grid)) {
  # The environmental splines transform each site's predictor. Averaging the
  # resulting model columns by raw group spread preserves that construction.
  inside <- which(spread >= interval[1L] & spread <= interval[2L])
  if (!length(inside)) {
    inside <- which.min(abs(spread - mean(interval)))
  }
  x <- spread[inside]
  cuts <- unique(stats::quantile(x, seq(0, 1, length.out = bins + 1L), names = FALSE))
  if (length(cuts) < 2L) {
    return(matrix(rep(colMeans(basis[inside, , drop = FALSE]), each = length(grid)),
                  nrow = length(grid)))
  }
  bin <- findInterval(x, cuts, all.inside = TRUE)
  means <- rowsum(cbind(x, basis[inside, , drop = FALSE]), bin, reorder = TRUE)
  means <- means / as.vector(table(bin))
  if (length(unique(means[, 1L])) == 1L) {
    value <- colMeans(means[, -1L, drop = FALSE])
    return(matrix(rep(value, each = length(grid)), nrow = length(grid)))
  }
  vapply(seq_len(ncol(basis)), function(j) {
    stats::approx(means[, 1L], means[, j + 1L], xout = grid, rule = 2, ties = mean)$y
  }, numeric(length(grid)))
}

.information_prediction <- function(design) {
  X <- .position_layout(design, TRUE)$X
  grid <- data.frame(effect = "prediction", predictor = "joint",
                     gradient = seq_len(nrow(X)))
  list(blocks = list(list(C = X, grid = grid, columns = seq_len(ncol(X)))),
       matrix = X, grid = grid, response_scale = TRUE)
}
