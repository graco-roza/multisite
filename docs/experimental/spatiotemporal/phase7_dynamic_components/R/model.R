# Spatial: {shared, turnover, nestedness}; temporal: {retained, loss, gain}; fractional multinomial.
# Spatiotemporal: the four Tatsumi magnitudes by log-link ridge quasi-Poisson, the signed cross by ridge.
st7_design <- function(p, z, basis) {
  d <- if (z$type == "local") st6_local_design(p, z, basis) else st5_design(p, z, basis)
  a <- do.call(rbind, z$rows$a)
  add <- function(x, name, predictor, group) { d$x <<- cbind(d$x, matrix(x, ncol = 1, dimnames = list(NULL, name)))
    d$columns <<- rbind(d$columns, data.frame(name, predictor, group)) }
  if (z$type == "change") {
    add(z$initial_turnover, "initial_turnover", "", "nuisance")
    add(log(pmax(rowSums(p$x[a[, 1], , drop = FALSE]) + rowSums(p$x[a[, 2], , drop = FALSE]), 1)), "initial_richness", "", "nuisance")
    d$missing <- d$missing | !is.finite(z$initial_turnover)
  }
  for (v in basis$vars) { s <- .st6_spline(basis, v, p$env[, v])$z; knot <- attr(basis$native$splines[[match(v, basis$vars)]], "Boundary.knots")
    s <- pmin(pmax(s, knot[1]), knot[2]); q <- matrix(s[a]^2, nrow(a)); add(rowSums(q), paste0(v, ":Q"), v, "position") }
  d
}
.st7_pois <- function(X, y, w, lambda) {
  pen <- diag(c(0, rep(lambda, ncol(X) - 1L)), ncol(X)); m <- sum(w * y)
  if (m < 1e-12) return(NULL)
  # Scaling by the mean makes the penalty comparable across components.
  y <- y / m; val <- function(b) { e <- drop(X %*% b); sum(w * (exp(e) - y * e)) + sum(diag(pen) * b^2) }
  b <- rep(0, ncol(X))
  for (i in 1:60) { mu <- exp(drop(X %*% b)); g <- crossprod(X, w * (y - mu)) - 2 * pen %*% b
    s <- drop(solve(crossprod(X, X * (w * mu)) + 2 * pen + diag(1e-10, ncol(X)), g)); f <- val(b); h <- 1
    while (h > 1e-6 && !(val(b + h * s) <= f + 1e-12)) h <- h / 2
    b <- b + h * s; if (max(abs(h * s)) < 1e-8) break }
  c(b[1] + log(m), b[-1])
}
st7_fit <- function(z, d, i, family, lambda, columns = colnames(d$x)) {
  w <- .st5_weight_response(z, i); pr <- .st5_prepare(d$x[i, columns, drop = FALSE], w)
  Y <- (if (family == "ridge") z$cross else z$phi)[i, , drop = FALSE]
  m <- switch(family,
    simplex = { Y <- pmax(Y, 0); A <- cbind(pmax(1 - rowSums(Y), 0), Y); .st6_multinomial(pr$X, A / rowSums(A), w, lambda) },
    poisson = apply(abs(Y), 2, function(y) .st7_pois(pr$X, y, w, lambda), simplify = FALSE),
    ridge = .st5_ridge(pr$X, Y, w, lambda))
  list(m = m, center = pr$center, scale = pr$scale, family = family, names = colnames(Y))
}
st7_predict <- function(f, d) {
  X <- cbind(1, sweep(sweep(d$x[, names(f$center), drop = FALSE], 2, f$center), 2, f$scale, "/"))
  out <- switch(f$family, ridge = X %*% f$m,
    poisson = sapply(f$m, function(b) if (is.null(b)) rep(0, nrow(X)) else exp(pmin(drop(X %*% b), 5))),
    simplex = { mu <- matrix(rep(f$m$on, each = nrow(X)) * 0, nrow(X)); e <- cbind(0, X %*% f$m$coef); e <- exp(e - do.call(pmax, as.data.frame(e)))
      mu[, f$m$on] <- e / rowSums(e); mu[, -1, drop = FALSE] })
  if (f$family == "poisson") out <- sweep(out, 2, c(-1, 1, 1, -1), "*")
  colnames(out) <- f$names; out[d$missing, ] <- NA; out
}
.st7_target <- function(z, family) if (family == "ridge") z$cross else z$phi
st7_loss <- function(z, mu, j, family) { e <- (.st7_target(z, family)[j, , drop = FALSE] - mu[j, , drop = FALSE])^2
  colSums(e * .st5_weight_response(z, j)) }
.st7_folds <- function(p, z, method, blocks, n) Filter(Negate(is.null), lapply(st5_folds(z, method, n, blocks), function(f) {
  sub <- function(i) { y <- st5_subset(z, i); for (k in "cross") if (!is.null(z[[k]])) y[[k]] <- z[[k]][i, , drop = FALSE]
    if (!is.null(z$initial_turnover)) y$initial_turnover <- z$initial_turnover[i]; y }
  tr <- sub(f$train); te <- sub(f$test); basis <- st5_basis(p, tr); a <- st7_design(p, tr, basis); b <- st7_design(p, te, basis)
  ok <- function(y, d) which(!d$missing & complete.cases(y$phi) & (if (is.null(y$cross)) TRUE else complete.cases(y$cross)))
  i <- ok(tr, a); j <- ok(te, b); if (length(i) < 10L || !length(j)) return(NULL)
  list(tr = tr, te = te, a = a, b = b, i = i, j = j, train = f$train, test = f$test)
}))
# Interpolation within the sampled range only: random site blocks or blocks of dates.
st7_validate <- function(p, z, family, method = "temporal", blocks = NULL, n = 4L, grid = 10^seq(-5, 0)) {
  out <- lapply(.st7_folds(p, z, method, blocks, n), function(d) {
    inner <- .st7_folds(p, d$tr, method, blocks, n); sdv <- pmax(apply(.st7_target(d$tr, family)[d$i, , drop = FALSE], 2, var), 1e-12)
    sc <- vapply(grid, function(l) mean(vapply(inner, function(e) sum(st7_loss(e$te, st7_predict(st7_fit(e$tr, e$a, e$i, family, l), e$b), e$j, family) / sdv), 0)), 0)
    d$lambda <- if (length(inner)) grid[which.min(sc)] else .01; d$fit <- st7_fit(d$tr, d$a, d$i, family, d$lambda); d$mu <- st7_predict(d$fit, d$b); d })
  list(folds = out, family = family, method = method)
}
# Held-out Shapley importance of predictors per component; negative values are kept.
st7_importance <- function(v) {
  vars <- sort(setdiff(unique(unlist(lapply(v$folds, function(d) d$a$columns$predictor))), "")); k <- length(vars); sets <- 0:(2^k - 1L)
  L <- t(vapply(sets, function(s) { on <- vars[bitwAnd(s, 2L^(seq_len(k) - 1L)) > 0]
    rowMeans(vapply(v$folds, function(d) st7_loss(d$te, st7_predict(st7_fit(d$tr, d$a, d$i, v$family, d$lambda,
      d$a$columns$name[d$a$columns$predictor %in% c("", on)]), d$b), d$j, v$family), numeric(ncol(.st7_target(v$folds[[1]]$te, v$family))))) },
    numeric(ncol(.st7_target(v$folds[[1]]$te, v$family)))))
  V <- 1 - sweep(L, 2, L[1, ], "/"); size <- vapply(sets, function(s) sum(bitwAnd(s, 2L^(seq_len(k) - 1L)) > 0), 0)
  nm <- colnames(.st7_target(v$folds[[1]]$te, v$family))
  do.call(rbind, lapply(seq_len(k), function(j) { s <- which(bitwAnd(sets, 2L^(j - 1L)) == 0); u <- s + 2L^(j - 1L)
    data.frame(feature = vars[j], response = nm, importance = colSums(factorial(size[s]) * factorial(k - size[s] - 1) / factorial(k) * (V[u, , drop = FALSE] - V[s, , drop = FALSE])), skill = V[nrow(V), ]) }))
}
