#' Fitted environmental response of homogenisation and differentiation
#'
#' Shows how the four parts of the change (`LH`, `LD`, `GH`, `GD`) and the derived `H`, `F`, `N` and `A` respond along each environmental gradient, in the original units of the predictor,
#' for pairs of sites (`q = 2`). For one gradient at a time, the values of that predictor in the two sites at the two dates are changed so that **one** of four quantities takes a
#' target value, and everything else is held at what was observed:
#' * `init_position`: the initial mean of the two sites (their environmental context at the start);
#' * `init_spread`: the initial difference between the two sites;
#' * `change_position`: the change in the mean of the two sites between the dates;
#' * `change_spread`: the change in the difference between the two sites.
#'
#' Initial conditions and changes are different things: a high initial forest cover is not an increase in forest cover. The model features are **rebuilt** from the modified site values
#' (never by editing spline columns), and a modified configuration is used only if it is supported: every one of its site values stays inside the observed range of the predictor and
#' inside the observed joint environment (see `support`). The same reference combinations are used at every point of a curve and
#' for the interquartile contrast (25th to 75th percentile of the gradient); if too few combinations remain, the gradient is shortened symmetrically (down to 5 points) and flagged, otherwise the curve is reported as unsupported.
#' A response is flagged `extreme_flag` if a fitted mean exceeds twice the largest observed value or is not finite. The curves are fitted associations, not causal effects.
#'
#' @param model An `st_change_model` fitted to `q = 2` transitions.
#' @param predictors Optional predictors to keep.
#' @param n Number of points along each gradient (5th to 95th percentile of the observed quantity).
#' @param rows Maximum number of combinations used as reference rows (a reproducible random subset).
#' @param min_common Minimum number of common reference combinations; also at least `min_share` of the candidates.
#' @param min_share Minimum share of the candidate combinations that must remain.
#' @param seed Random seed for the reference rows.
#' @param support How the joint environment is checked, on top of every value staying inside the observed range of its predictor.
#'   `"mahalanobis"` (default): a modified configuration is supported if the Mahalanobis distance of each of its site-date environments (all predictors together) from the centre of the observed site-date environments is
#'   no larger than the `level` quantile of the observed distances. This is the usual univariate-plus-combinational extrapolation check; it respects correlations among predictors and, unlike the bin rule, does not
#'   reject predictors that vary only among sites or metacommunities. `"bins"`: the stricter rule that every site-date environment falls in an occupied cell of a grid of 0.75 standard deviations over all predictors,
#'   which becomes very sparse with several predictors.
#' @param level Quantile of the observed Mahalanobis distances used as the limit (default 0.995).
#' @return A list of data frames: `curves` (one row per variable, quantity and gradient value, with the fitted `LH`, `LD`, `GH`, `GD`, `H`, `F`, `N`, `A`),
#'   `contrasts` (interquartile contrasts of the same responses) and `status` (whether each curve is supported).
#' @seealso [st_change_model()], [st_contributions()]
#' @md
#' @export
st_response <- function(model, predictors = NULL, n = 15L, rows = 500L, min_common = 20L, min_share = .25, seed = 19L, support = c("mahalanobis", "bins"), level = .995) {
  support <- match.arg(support)
  stopifnot(inherits(model, "st_change_model")); tr <- model$transitions; if (tr$q != 2L) stop("Response curves are defined for pairs of sites (q = 2).")
  p <- tr$p; basis <- model$basis; vars <- basis$vars; if (!is.null(predictors)) { if (!all(predictors %in% vars)) stop("Unknown predictor: ", paste(setdiff(predictors, vars), collapse = ", ")); vars <- predictors }
  if (!all(model$estimable)) stop("A component is not estimable; response functions need all four.")
  valid <- model$valid; N <- length(valid); take <- .zst_seeded(seed, if (N > rows) sort(sample.int(N, rows)) else seq_len(N)); ro <- valid[take]
  Xrows <- model$X[take, , drop = FALSE]; Ymax <- apply(model$Y, 2, max); B <- model$B; n_rows <- length(ro)
  gE <- function(k, t) p$env[t[ro, k], basis$vars, drop = FALSE]; Ea0 <- gE(1, tr$a); Eb0 <- gE(2, tr$a); Ea1 <- gE(1, tr$b); Eb1 <- gE(2, tr$b)
  sup <- .st_support_fn(p, basis$vars, support, level); curves <- contr <- status <- list(); cn <- colnames(Xrows)
  for (v in vars) {
    j <- match(v, basis$vars); a0 <- Ea0[, j]; b0 <- Eb0[, j]; a1 <- Ea1[, j]; b1 <- Eb1[, j]; lo <- min(p$env[, v], na.rm = TRUE); hi <- max(p$env[, v], na.rm = TRUE)
    P0 <- (a0 + b0) / 2; S0 <- abs(a0 - b0); P1 <- (a1 + b1) / 2; S1 <- abs(a1 - b1); dP <- P1 - P0; dS <- S1 - S0; o0 <- ifelse(a0 >= b0, 1, -1); o1 <- ifelse(a1 >= b1, 1, -1)
    has <- c(init_position = any(paste0(v, c(":P", ":Q")) %in% cn), init_spread = any(paste0(v, ":S", 1:3) %in% cn), change_position = paste0(v, ":dP") %in% cn, change_spread = any(paste0(v, ":dS", 1:3) %in% cn))
    quantity <- list(init_position = P0, init_spread = S0, change_position = dP, change_spread = dS)
    modify <- function(feat, g) switch(feat,
      init_position = { s <- g - P0; list(a0 + s, b0 + s, a1 + s, b1 + s, ok = rep(TRUE, n_rows)) },
      init_spread = { s1 <- g + dS; list(P0 + o0 * g / 2, P0 - o0 * g / 2, P1 + o1 * s1 / 2, P1 - o1 * s1 / 2, ok = s1 >= 0 & g >= 0) },
      change_position = { s <- g - dP; list(a0, b0, a1 + s, b1 + s, ok = rep(TRUE, n_rows)) },
      change_spread = { s1 <- S0 + g; list(a0, b0, P1 + o1 * s1 / 2, P1 - o1 * s1 / 2, ok = s1 >= 0) })
    setj <- function(M, x) { M[, j] <- x; M }
    support_at <- function(feat, g) { m <- modify(feat, g); ok <- m$ok & Reduce(`&`, lapply(m[1:4], function(u) is.finite(u) & u >= lo & u <= hi)); if (!any(ok)) return(ok)
      Ms <- list(setj(Ea0, m[[1]]), setj(Eb0, m[[2]]), setj(Ea1, m[[3]]), setj(Eb1, m[[4]])); ok & Reduce(`&`, lapply(Ms, function(M) { r_ <- rep(FALSE, nrow(M)); r_[ok] <- sup(M[ok, , drop = FALSE]); r_ })) }
    predict_at <- function(feat, g, ref) { m <- modify(feat, g)
      f0 <- .st_features(basis, v, Ea0[ref, , drop = FALSE], Eb0[ref, , drop = FALSE], m[[1]][ref], m[[2]][ref]); f1 <- .st_features(basis, v, Ea1[ref, , drop = FALSE], Eb1[ref, , drop = FALSE], m[[3]][ref], m[[4]][ref])
      Xm <- Xrows[ref, , drop = FALSE]; put <- function(nm, val) { k <- nm[nm %in% cn]; if (length(k)) Xm[, k] <<- val[, match(k, nm), drop = FALSE] }
      put(paste0(v, c(":P", ":S1", ":S2", ":S3", ":Q")), f0); put(paste0(v, c(":dP", ":dS1", ":dS2", ":dS3")), f1[, 1:4] - f0[, 1:4]); .st_mu(Xm, B) }
    for (feat in names(quantity)) {
      st <- function(s) status[[length(status) + 1L]] <<- data.frame(variable = v, feature = feat, status = s)
      if (!has[[feat]]) { st("not in the model"); next }
      qv <- quantity[[feat]]; qv <- qv[is.finite(qv)]; if (length(unique(round(qv, 8))) < 4) { st("unsupported: no gradient variation"); next }
      grid <- seq(stats::quantile(qv, .05), stats::quantile(qv, .95), length.out = n); g25 <- stats::quantile(qv, .25, names = FALSE); g75 <- stats::quantile(qv, .75, names = FALSE)
      Sg <- sapply(grid, function(g) support_at(feat, g)); s25 <- support_at(feat, g25); s75 <- support_at(feat, g75); idxs <- seq_along(grid); need <- max(min_common, ceiling(min_share * n_rows)); shortened <- FALSE
      repeat { common <- Reduce(`&`, c(lapply(idxs, function(k) Sg[, k]), list(s25, s75))); if (sum(common) >= need) break
        if (length(idxs) <= 5) { common <- NULL; break }; idxs <- if (length(idxs) %% 2 == 0) idxs[-1] else idxs[-length(idxs)]; shortened <- TRUE }
      if (is.null(common)) { st("unsupported: too few common reference observations"); next }
      ref <- which(common); eff <- range(grid[idxs])
      for (gi in idxs) { M <- predict_at(feat, grid[gi], ref); cm <- colMeans(M); D <- colMeans(.st_derived(M))
        curves[[length(curves) + 1L]] <- data.frame(variable = v, feature = feat, grid_index = gi, gradient_value = grid[gi], n_reference = length(ref), n_candidate_rows = n_rows, gradient_shortened = shortened, extreme_flag = any(!is.finite(cm)) || any(cm > 2 * Ymax), t(D)) }
      Ml <- predict_at(feat, g25, ref); Mh <- predict_at(feat, g75, ref); dd <- colMeans(.st_derived(Mh)) - colMeans(.st_derived(Ml)); cm <- c(colMeans(Ml), colMeans(Mh))
      contr[[length(contr) + 1L]] <- data.frame(variable = v, feature = feat, gradient_low = g25, gradient_high = g75, contrast_size = g75 - g25, n_reference = length(ref), n_candidate_rows = n_rows, gradient_shortened = shortened, effective_low = eff[1], effective_high = eff[2],
        dLH = dd[["LH"]], dLD = dd[["LD"]], dGH = dd[["GH"]], dGD = dd[["GD"]], dH = dd[["H"]], dF = dd[["F"]], dN = dd[["F"]] - dd[["H"]], dA = dd[["F"]] + dd[["H"]], extreme_flag = any(!is.finite(cm)) || any(cm > 2 * rep(Ymax, 2)))
      st(if (shortened) "supported (gradient shortened)" else "supported") } }
  bind <- function(l) if (length(l)) { r <- do.call(rbind, l); rownames(r) <- NULL; r }
  structure(list(curves = bind(curves), contrasts = bind(contr), status = bind(status)), class = "st_response")
}

#' @rdname st_response
#' @param x An `st_response` object.
#' @param ... Unused.
#' @export
print.st_response <- function(x, ...) { cat("st_response: ", nrow(x$curves), " curve points, ", nrow(x$contrasts), " interquartile contrasts\n", sep = ""); print(table(x$status$status)); invisible(x) }

# ---- internals ----
# Mean predicted magnitudes (n x 4) from design rows and the four coefficient sets.
.st_mu <- function(Xm, B) vapply(1:4, function(j) { Bj <- B[[j]]; Z <- sweep(sweep(Xm[, names(Bj$center), drop = FALSE], 2, Bj$center), 2, Bj$scale, "/"); exp(Bj$b[1] + drop(Z %*% Bj$b[-1])) }, numeric(nrow(Xm)))
# Features of predictor v for two-site configurations, rebuilt from the cell values (other predictors keep their observed values): P, S1-S3 and the squared standardised position.
.st_features <- function(basis, v, Ea, Eb, a, b) {
  j <- match(v, basis$vars); n <- length(a); Ea[, j] <- a; Eb[, j] <- b
  u <- ugdm_design(rbind(Ea, Eb), cbind(seq_len(n), n + seq_len(n)), ref = list(environment_basis = basis$native))
  knot <- attr(basis$native$splines[[j]], "Boundary.knots"); zq <- function(x) pmin(pmax(.zst_spline(basis, v, x)$z, knot[1]), knot[2])
  cbind(P = u$Xpos[, j], S1 = u$Xdir[, 3 * (j - 1) + 1], S2 = u$Xdir[, 3 * (j - 1) + 2], S3 = u$Xdir[, 3 * (j - 1) + 3], Q = zq(a)^2 + zq(b)^2)
}
# Joint environmental support of site-date environments (cells x predictors). "mahalanobis": distance from the centre of the observed cells no larger than the `level` quantile of the observed distances
# (covariance lightly regularised so collinear predictors stay usable). "bins": occupied cells of a grid of 0.75 standard deviations.
.st_support_fn <- function(p, vars, type = "mahalanobis", level = .995, width = .75) {
  E <- p$env[, vars, drop = FALSE]; E <- E[stats::complete.cases(E), , drop = FALSE]; mu <- colMeans(E); sdv <- apply(E, 2, stats::sd) + 1e-12
  if (type == "bins") { key <- function(M) do.call(paste, c(lapply(seq_along(vars), function(j) floor((M[, j] - mu[j]) / sdv[j] / width)), sep = ",")); occ <- unique(key(E)); return(function(M) key(M) %in% occ) }
  Z <- sweep(sweep(E, 2, mu), 2, sdv, "/"); S <- stats::cov(Z) + diag(1e-6, ncol(Z)); Si <- solve(S); md <- function(M) rowSums((sweep(sweep(M, 2, mu), 2, sdv, "/") %*% Si) * sweep(sweep(M, 2, mu), 2, sdv, "/"))
  thr <- stats::quantile(md(E), level, names = FALSE); function(M) md(M) <= thr
}
# Largest difference between the model's observed features and the features rebuilt from the raw predictor values (should be zero).
.st_reconstruction_error <- function(model, rows = 200L) {
  tr <- model$transitions; p <- tr$p; basis <- model$basis; ro <- model$valid[seq_len(min(rows, length(model$valid)))]; Xr <- model$X[seq_along(ro), , drop = FALSE]; err <- 0
  gE <- function(k, t) p$env[t[ro, k], basis$vars, drop = FALSE]; Ea0 <- gE(1, tr$a); Eb0 <- gE(2, tr$a); Ea1 <- gE(1, tr$b); Eb1 <- gE(2, tr$b)
  for (v in basis$vars) { j <- match(v, basis$vars); f0 <- .st_features(basis, v, Ea0, Eb0, Ea0[, j], Eb0[, j]); f1 <- .st_features(basis, v, Ea1, Eb1, Ea1[, j], Eb1[, j]); got <- cbind(f0, f1[, 1:4] - f0[, 1:4]); nm <- paste0(v, c(":P", ":S1", ":S2", ":S3", ":Q", ":dP", ":dS1", ":dS2", ":dS3")); k <- nm %in% colnames(Xr)
    if (any(k)) err <- max(err, abs(got[, k, drop = FALSE] - Xr[, nm[k], drop = FALSE]), na.rm = TRUE) }
  err
}
