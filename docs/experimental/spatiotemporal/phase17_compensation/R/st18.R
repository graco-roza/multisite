# Phase XVII diagnostic extension (k = 2): unpenalised quasi-Poisson fits, deviance, coefficients and response functions rebuilt from valid two-cell configurations.
# Uses the frozen design (st8_design / st6_basis / zetaGDUM::ugdm_design) and fit routine (.st7_pois with lambda = 0); no regularisation, no validation.
suppressMessages(library(data.table))
st18_comp <- c("LH", "LD", "GH", "GD"); st18_sign <- c(-1, 1, -1, 1)
st18_dev <- function(y, mu, w) { mu <- pmax(mu, 1e-300); 2 * sum(w * (ifelse(y > 0, y * log(y / mu), 0) - (y - mu))) }
# standardise with the frozen weighted rule, drop constant columns (frozen), then exactly redundant columns (QR)
st18_prep <- function(X, w) {
  pr <- .st5_prepare(X, w); keep <- names(pr$center); Z <- pr$X; dropped_red <- character()
  if (ncol(Z) > 1L) { q <- qr(Z, tol = 1e-9); if (q$rank < ncol(Z)) { ok <- sort(q$pivot[seq_len(q$rank)]); dropped_red <- colnames(Z)[-ok][colnames(Z)[-ok] != "intercept"]; Z <- Z[, ok, drop = FALSE]; keep <- setdiff(colnames(Z), "intercept") } }
  list(Z = Z, cols = setdiff(colnames(Z), "intercept"), center = pr$center[setdiff(colnames(Z), "intercept")], scale = pr$scale[setdiff(colnames(Z), "intercept")], constant = pr$constant, redundant = dropped_red, rank = qr(Z)$rank)
}
st18_fit1 <- function(Z, y, w) {
  b <- .st7_pois(Z, y, w, 0); if (is.null(b)) return(list(b = NULL, mu = rep(0, length(y)), converged = NA, score = NA_real_, fail = "component is zero in every row"))
  mu <- exp(drop(Z %*% b)); g <- drop(crossprod(Z, w * (y - mu))) / max(sum(w * y), 1e-12)
  list(b = b, mu = mu, converged = all(is.finite(b)) && max(abs(g)) < 1e-6, score = max(abs(g)), fail = NA_character_)
}
st18_feat <- function(basis, v, Ea, Eb, a, b) {   # model features of variable v for two-cell configurations (a, b are the cell values of v); other variables keep their observed values
  j <- match(v, basis$vars); n <- length(a); Ea[, j] <- a; Eb[, j] <- b
  u <- zetaGDUM::ugdm_design(rbind(Ea, Eb), cbind(seq_len(n), n + seq_len(n)), ref = list(environment_basis = basis$native))
  knot <- attr(basis$native$splines[[j]], "Boundary.knots"); zq <- function(x) pmin(pmax(.st6_spline(basis, v, x)$z, knot[1]), knot[2])
  cbind(P = u$Xpos[, j], S1 = u$Xdir[, 3 * (j - 1) + 1], S2 = u$Xdir[, 3 * (j - 1) + 2], S3 = u$Xdir[, 3 * (j - 1) + 3], Q = zq(a)^2 + zq(b)^2)
}
st18_derived <- function(M) cbind(LH = -M[, 1], LD = M[, 2], GH = -M[, 3], GD = M[, 4], H = M[, 1] + M[, 3], F = M[, 2] + M[, 4], N = (M[, 2] + M[, 4]) - (M[, 1] + M[, 3]), A = (M[, 2] + M[, 4]) + (M[, 1] + M[, 3]))
st18_study <- function(r, inp, budget = 300L, ngrid = 25L, nrow_curve = 600L) {
  x <- inp[[r]]; p <- st17_p(x, TRUE); if (is.null(p) || !ncol(p$env)) return(list(study = r, fail = "no complete environment"))
  z <- st17_data(p, 2L, 1, budget); if (is.null(z)) return(list(study = r, fail = "no matched annual contrasts with two cells at both endpoints"))
  coords <- x$coords[p$sites, , drop = FALSE]; basis <- st6_basis(p, sort(unique(c(z$a, z$b)))); d <- st8_design(p, z, basis, coords, FALSE, FALSE)
  valid <- which(!d$missing & complete.cases(z$phi) & is.finite(z$y)); if (length(valid) < 10) return(list(study = r, fail = paste("only", length(valid), "valid matched combinations")))
  w <- .st5_weight_response(z, valid); X <- d$x[valid, , drop = FALSE]; Y <- abs(z$phi[valid, , drop = FALSE]); meta <- d$columns
  nuis_cols <- meta$name[meta$group %in% c("nuisance", "geography")]; env_cols <- meta$name[meta$predictor != ""]; vars <- basis$vars
  pn <- st18_prep(X[, nuis_cols, drop = FALSE], w); pf <- st18_prep(X[, c(nuis_cols, env_cols), drop = FALSE], w); n <- length(valid)
  fits <- list(); diag <- list(); coefs <- list(); dev <- list()
  null_Z <- matrix(1, n, 1, dimnames = list(NULL, "intercept"))
  muN <- muF <- matrix(NA_real_, n, 4); devrow <- list()
  for (j in 1:4) {
    f0 <- st18_fit1(null_Z, Y[, j], w); fn <- st18_fit1(pn$Z, Y[, j], w); ff <- st18_fit1(pf$Z, Y[, j], w); fits[[j]] <- list(null = f0, nuis = fn, full = ff)
    if (is.null(ff$b) || is.null(f0$b)) { diag[[j]] <- data.table(study = r, component = st18_comp[j], model = c("null", "nuisance", "full"), n_rows = n, status = "not estimable: component zero in every row"); next }
    muN[, j] <- fn$mu; muF[, j] <- ff$mu; d0 <- st18_dev(Y[, j], f0$mu, w); dn <- st18_dev(Y[, j], fn$mu, w); df <- st18_dev(Y[, j], ff$mu, w)
    dev[[j]] <- data.table(study = r, component = st18_comp[j], dev_null = d0, dev_nuisance = dn, dev_full = df, D2_full = 1 - df / d0, D2_nuisance = 1 - dn / d0, D2_env = 1 - df / dn, dD2_env = (1 - df / d0) - (1 - dn / d0), nested_ok = df <= dn + 1e-8 * abs(dn))
    mk <- function(m, fit, pr, nm) data.table(study = r, component = st18_comp[j], model = nm, n_rows = n, n_contrasts = length(unique(z$rows$period[valid])), n_columns_designed = if (nm == "full") length(c(nuis_cols, env_cols)) else if (nm == "nuisance") length(nuis_cols) else 0L, n_columns_fitted = if (is.null(pr)) 0L else length(pr$cols), rank = if (is.null(pr)) 1L else pr$rank,
      dropped_constant = if (is.null(pr)) "" else paste(pr$constant, collapse = ";"), dropped_redundant = if (is.null(pr)) "" else paste(pr$redundant, collapse = ";"), converged = fit$converged, max_score = fit$score, nonfinite_predictions = sum(!is.finite(fit$mu)), max_prediction_ratio = max(fit$mu) / max(Y[, j]), saturated = (if (is.null(pr)) 1L else pr$rank) >= n - 1L, status = "fitted")
    diag[[j]] <- rbind(mk(m, f0, NULL, "null"), mk(m, fn, pn, "nuisance"), mk(m, ff, pf, "full"))
    cf <- function(fit, pr, nm) { nmv <- c("(Intercept)", pr$cols); data.table(study = r, component = st18_comp[j], model = nm, term = nmv, coefficient = fit$b, column_center = c(NA_real_, unname(pr$center)), column_scale = c(NA_real_, unname(pr$scale)), status = "estimated") }
    cdrop <- function(pr, nm, allc) data.table(study = r, component = st18_comp[j], model = nm, term = c(pr$constant, pr$redundant), coefficient = NA_real_, column_center = NA_real_, column_scale = NA_real_, status = c(rep("removed: constant", length(pr$constant)), rep("removed: exactly redundant", length(pr$redundant))))
    coefs[[j]] <- rbind(cf(ff, pf, "full"), cf(fn, pn, "nuisance"), cdrop(pf, "full"), cdrop(pn, "nuisance")) }
  # derived responses: in-sample weighted R2 (signed net change uses R2, not deviance)
  r2 <- function(obs, pred) 1 - sum(w * (obs - pred)^2) / sum(w * (obs - sum(w * obs))^2)
  T <- st18_derived(Y); derr <- NULL
  if (all(is.finite(muF)) && all(is.finite(muN))) { Fm <- st18_derived(muF); Nm <- st18_derived(muN); derr <- rbindlist(lapply(c("H", "F", "A", "N"), function(k) data.table(study = r, response = k, R2_full = r2(T[, k], Fm[, k]), R2_nuisance = r2(T[, k], Nm[, k]), dR2_env = r2(T[, k], Fm[, k]) - r2(T[, k], Nm[, k])))) }
  # spline / scaling parameters per variable
  par <- rbindlist(lapply(vars, function(v) { j <- match(v, vars); sp <- basis$native$splines[[j]]; kn <- attr(sp, "knots"); bk <- attr(sp, "Boundary.knots"); ce <- basis$native$center[[v]]; sc <- basis$native$scale[[v]]
    rbind(data.table(parameter = c("env_center", "env_scale", "boundary_knot_low", "boundary_knot_high"), value = c(ce, sc, bk[1], bk[2]), unit = "z or raw"), if (length(kn)) data.table(parameter = paste0("knot_", seq_along(kn)), value = as.numeric(kn), unit = "z"))[, `:=`(study = r, variable = v)] }))
  # ---- response functions ----
  set.seed(18); take <- if (n > nrow_curve) sort(sample.int(n, nrow_curve)) else seq_len(n); rows <- valid[take]
  gE <- function(idx, k, t) p$env[t[idx, k], vars, drop = FALSE]; Ea0 <- gE(rows, 1, z$a); Eb0 <- gE(rows, 2, z$a); Ea1 <- gE(rows, 1, z$b); Eb1 <- gE(rows, 2, z$b); Xrows <- d$x[rows, , drop = FALSE]
  center <- pf$center; scale <- pf$scale; beta <- sapply(1:4, function(j) { b <- fits[[j]]$full$b; if (is.null(b)) rep(NA_real_, 1 + length(pf$cols)) else b })
  predict_cols <- function(Xm) { Zs <- sweep(sweep(Xm[, names(center), drop = FALSE], 2, center), 2, scale, "/"); exp(cbind(1, Zs) %*% beta) }
  base_pred <- predict_cols(Xrows)
  # reconstruction check: rebuild observed features
  chk <- 0; for (v in vars) { j <- match(v, vars); f0 <- st18_feat(basis, v, Ea0, Eb0, Ea0[, j], Eb0[, j]); f1 <- st18_feat(basis, v, Ea1, Eb1, Ea1[, j], Eb1[, j]); got <- cbind(f0, f1[, 1:4] - f0[, 1:4]); want <- Xrows[, paste0(v, c(":P", ":S1", ":S2", ":S3", ":Q", ":dP", ":dS1", ":dS2", ":dS3"))]; chk <- max(chk, abs(got - want), na.rm = TRUE) }
  unit <- function(v) if (v %in% c("woody", "human")) 100 else 1; ulab <- c(temperature = "degrees C", precipitation = "mm", woody = "percentage points", human = "percentage points")
  curves <- list(); contr <- list(); quant <- c(0.05, .95)
  for (v in vars) { j <- match(v, vars); a0 <- Ea0[, j]; b0 <- Eb0[, j]; a1 <- Ea1[, j]; b1 <- Eb1[, j]; lo <- min(p$env[, v], na.rm = TRUE); hi <- max(p$env[, v], na.rm = TRUE)
    P0 <- (a0 + b0) / 2; S0 <- abs(a0 - b0); P1 <- (a1 + b1) / 2; S1 <- abs(a1 - b1); dP <- P1 - P0; dS <- S1 - S0; o0 <- ifelse(a0 >= b0, 1, -1); o1 <- ifelse(a1 >= b1, 1, -1)
    quantity <- list(init_position = P0, init_spread = S0, change_position = dP, change_spread = dS); cols_v <- paste0(v, c(":P", ":S1", ":S2", ":S3", ":Q", ":dP", ":dS1", ":dS2", ":dS3"))
    if (!all(cols_v %in% names(center))) next
    modify <- function(feat, g) { switch(feat,
      init_position = { s <- g - P0; list(a0 + s, b0 + s, a1 + s, b1 + s) },
      init_spread = { s1 <- g + dS; list(P0 + o0 * g / 2, P0 - o0 * g / 2, P1 + o1 * s1 / 2, P1 - o1 * s1 / 2, valid = s1 >= 0 & g >= 0) },
      change_position = { s <- g - dP; list(a0, b0, a1 + s, b1 + s) },
      change_spread = { s1 <- S0 + g; list(a0, b0, P1 + o1 * s1 / 2, P1 - o1 * s1 / 2, valid = s1 >= 0) }) }
    evalg <- function(feat, g) { m <- modify(feat, g); ok <- if (is.null(m$valid)) rep(TRUE, length(a0)) else m$valid; ok <- ok & Reduce(`&`, lapply(m[1:4], function(u) is.finite(u) & u >= lo & u <= hi)); if (!any(ok)) return(list(ok = ok, M = NULL))
      f0 <- st18_feat(basis, v, Ea0, Eb0, m[[1]], m[[2]]); f1 <- st18_feat(basis, v, Ea1, Eb1, m[[3]], m[[4]]); Xm <- Xrows; Xm[, paste0(v, c(":P", ":S1", ":S2", ":S3", ":Q"))] <- f0; Xm[, paste0(v, c(":dP", ":dS1", ":dS2", ":dS3"))] <- f1[, 1:4] - f0[, 1:4]
      M <- predict_cols(Xm); M[!ok, ] <- NA_real_; list(ok = ok, M = M) }
    for (feat in names(quantity)) { qv <- quantity[[feat]]; qv <- qv[is.finite(qv)]; if (length(unique(round(qv, 8))) < 4) next
      grid <- seq(quantile(qv, quant[1]), quantile(qv, quant[2]), length.out = ngrid); ev <- lapply(grid, function(g) evalg(feat, g)); ref_ok <- Reduce(`&`, lapply(ev, `[[`, "ok"))
      for (gi in seq_along(grid)) { e <- ev[[gi]]; if (is.null(e$M)) next; D <- st18_derived(e$M[e$ok, , drop = FALSE]); mx <- apply(e$M[e$ok, , drop = FALSE], 2, max)
        curves[[length(curves) + 1]] <- data.table(study = r, variable = v, feature = feat, grid_index = gi, gradient_value = grid[gi] * unit(v), unit = ulab[v], n_rows_supported = sum(e$ok), share_supported = mean(e$ok), extreme_flag = any(!is.finite(colMeans(e$M[e$ok, , drop = FALSE]))) || any(colMeans(e$M[e$ok, , drop = FALSE]) > 2 * apply(Y, 2, max)), t(colMeans(D))) }
      g25 <- quantile(qv, .25); g75 <- quantile(qv, .75); e1 <- evalg(feat, g25); e2 <- evalg(feat, g75); ok <- e1$ok & e2$ok
      if (sum(ok) >= 20) { lowM <- colMeans(e1$M[ok, , drop = FALSE]); highM <- colMeans(e2$M[ok, , drop = FALSE]); lo_d <- colMeans(st18_derived(e1$M[ok, , drop = FALSE])); hi_d <- colMeans(st18_derived(e2$M[ok, , drop = FALSE])); dd <- hi_d - lo_d
        contr[[length(contr) + 1]] <- data.table(study = r, variable = v, feature = feat, gradient_low = g25 * unit(v), gradient_high = g75 * unit(v), contrast_size = (g75 - g25) * unit(v), unit = ulab[v], n_rows = sum(ok), share_supported = mean(ok),
          dLH = dd["LH"], dLD = dd["LD"], dGH = dd["GH"], dGD = dd["GD"], dH = dd["H"], dF = dd["F"], dN = dd["F"] - dd["H"], dA = dd["F"] + dd["H"], extreme_flag = any(!is.finite(c(lowM, highM))) || any(c(lowM, highM) > 2 * apply(Y, 2, max)), low_LH = lowM[1], low_LD = lowM[2], low_GH = lowM[3], low_GD = lowM[4], high_LH = highM[1], high_LD = highM[2], high_GH = highM[3], high_GD = highM[4], max_obs_LH = max(Y[, 1]), max_obs_LD = max(Y[, 2]), max_obs_GH = max(Y[, 3]), max_obs_GD = max(Y[, 4])) } } }
  list(study = r, dev = rbindlist(dev), derived = derr, diag = rbindlist(diag, fill = TRUE), coefs = rbindlist(coefs, fill = TRUE), params = par, curves = rbindlist(curves, fill = TRUE), contrasts = rbindlist(contr, fill = TRUE), reconstruction_error = chk, n_rows = n, n_contrasts = length(unique(z$rows$period[valid])), mean_gross = mean(rowSums(Y)))
}
