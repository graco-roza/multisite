# Phase XVIII (k = 2): accumulated environmental change, unpenalised diagnostic models for longer lags, joint-support response functions,
# and the observed-trajectory decomposition of fitted environmental contributions. Frozen Phase VI-VIII code and the Phase XVII wrappers (st17.R, st18.R) are reused unchanged.
suppressMessages(library(data.table))
st19_unit <- c(temperature = 1, precipitation = 1, woody = 100, human = 100); st19_ulab <- c(temperature = "degrees C", precipitation = "mm", woody = "percentage points", human = "percentage points")
st19_pw <- function(x) { n <- length(x); if (n < 2) return(NA_real_); xs <- sort(x); 2 * sum((2 * seq_len(n) - n - 1) * xs) / (n * (n - 1)) }   # 2/[n(n-1)] sum_{i<j}|xi - xj|
# longest matched window: earliest and latest dates with at least 4 matched cells (>= 6 two-cell combinations); ties broken by number of matched cells
st19_window <- function(p, min_cells = 4L) {
  idx <- p$index; nt <- length(p$times); best <- NULL
  if (nt < 2) return(NULL)
  for (i in seq_len(nt - 1)) for (j in (i + 1):nt) { m <- sum(!is.na(idx[, i]) & !is.na(idx[, j])); if (m >= min_cells) { dur <- p$times[j] - p$times[i]; if (is.null(best) || dur > best$dur || (dur == best$dur && m > best$m)) best <- list(i = i, j = j, dur = dur, m = m) } }
  best
}
# regional environmental quantities per temporal contrast, same matched cells at both endpoints, original units
st19_envchange <- function(p, z, r, lagcat) {
  pr <- unique(data.table(period = z$rows$period, initial = z$rows$initial, final = z$rows$final)); out <- list()
  for (k in seq_len(nrow(pr))) { i <- match(pr$initial[k], p$times); j <- match(pr$final[k], p$times); s <- which(!is.na(p$index[, i]) & !is.na(p$index[, j])); n <- length(s)
    for (v in colnames(p$env)) { x0 <- p$env[p$index[s, i], v]; x1 <- p$env[p$index[s, j], v]; u <- st19_unit[v]; lg <- pr$final[k] - pr$initial[k]
      out[[length(out) + 1]] <- data.table(study = r, lagcat = lagcat, period = pr$period[k], initial = pr$initial[k], final = pr$final[k], lag = lg, n_cells = n, variable = v, unit = st19_ulab[v], P_initial = mean(x0) * u, S_initial = st19_pw(x0) * u, P_final = mean(x1) * u, S_final = st19_pw(x1) * u,
        dP = (mean(x1) - mean(x0)) * u, dS = (st19_pw(x1) - st19_pw(x0)) * u, M = mean(abs(x1 - x0)) * u, dP_per_year = (mean(x1) - mean(x0)) * u / lg, dS_per_year = (st19_pw(x1) - st19_pw(x0)) * u / lg, M_per_year = mean(abs(x1 - x0)) * u / lg) } }
  rbindlist(out)
}
st19_prepare <- function(p, z, coords, basis = NULL) {
  if (is.null(basis)) basis <- st6_basis(p, sort(unique(c(z$a, z$b)))); d <- st8_design(p, z, basis, coords, FALSE, FALSE)
  valid <- which(!d$missing & complete.cases(z$phi) & is.finite(z$y)); list(p = p, z = z, coords = coords, basis = basis, d = d, valid = valid, w = if (length(valid)) .st5_weight_response(z, valid) else NULL)
}
# unpenalised fits (frozen .st7_pois with lambda = 0): null, nuisance and full, four components
st19_fit <- function(S) {
  X <- S$d$x[S$valid, , drop = FALSE]; Y <- abs(S$z$phi[S$valid, , drop = FALSE]); w <- S$w; meta <- S$d$columns
  nuis <- meta$name[meta$group %in% c("nuisance", "geography")]; envc <- meta$name[meta$predictor != ""]; pn <- st18_prep(X[, nuis, drop = FALSE], w); pf <- st18_prep(X[, c(nuis, envc), drop = FALSE], w)
  nullZ <- matrix(1, nrow(X), 1, dimnames = list(NULL, "intercept")); fits <- lapply(1:4, function(j) list(null = st18_fit1(nullZ, Y[, j], w), nuis = st18_fit1(pn$Z, Y[, j], w), full = st18_fit1(pf$Z, Y[, j], w)))
  B <- lapply(1:4, function(j) if (is.null(fits[[j]]$full$b)) NULL else list(b = fits[[j]]$full$b, center = pf$center, scale = pf$scale))
  list(X = X, Y = Y, w = w, pn = pn, pf = pf, fits = fits, nuis = nuis, envc = envc, B = B)
}
# full-model betas rebuilt from the stored Phase XVII coefficient table (no refit)
st19_B_from_table <- function(ct, r) lapply(c("LH", "LD", "GH", "GD"), function(cp) { k <- ct[study == r & component == cp & model == "full" & record_type == "coefficient" & status == "estimated"]; if (!nrow(k)) return(NULL); i <- k[term != "(Intercept)"]; list(b = c(k[term == "(Intercept)", coefficient], i$coefficient), center = setNames(i$column_center, i$term), scale = setNames(i$column_scale, i$term)) })
st19_eta <- function(Xm, Bj) { cols <- names(Bj$center); Z <- sweep(sweep(Xm[, cols, drop = FALSE], 2, Bj$center), 2, Bj$scale, "/"); Bj$b[1] + drop(Z %*% Bj$b[-1]) }
st19_mu <- function(Xm, B) sapply(1:4, function(j) if (is.null(B[[j]])) rep(NA_real_, nrow(Xm)) else exp(st19_eta(Xm, B[[j]])))
# ---- observed-trajectory decomposition (E0 = initial conditions at both endpoints, E1 = observed) ----
st19_traj <- function(X, B, vars, Ymax) {
  chg <- grep(":(dP|dS[123])$", colnames(X), value = TRUE); n <- nrow(X); nv <- length(vars); e <- array(NA_real_, c(n, 4, nv), dimnames = list(NULL, c("LH", "LD", "GH", "GD"), vars)); mu0 <- mu1 <- matrix(NA_real_, n, 4); deta_tot <- matrix(NA_real_, n, 4); dif <- matrix(NA_real_, n, 4)
  for (j in 1:4) { Bj <- B[[j]]; if (is.null(Bj)) next; cols <- names(Bj$center); cs <- Bj$b[-1] / Bj$scale; names(cs) <- cols
    eta1 <- st19_eta(X, Bj); dv <- sapply(vars, function(v) { cc <- intersect(cols, grep(paste0("^", v, ":(dP|dS[123])$"), chg, value = TRUE)); if (!length(cc)) rep(0, n) else drop(X[, cc, drop = FALSE] %*% cs[cc]) }); if (!is.matrix(dv)) dv <- matrix(dv, ncol = nv)
    dt <- rowSums(dv); m0 <- exp(eta1 - dt); m1 <- exp(eta1); fac <- ifelse(abs(dt) < 1e-8, 1 + dt / 2, expm1(dt) / dt)   # expm1(d)/d with the series near zero
    for (k in seq_len(nv)) e[, j, k] <- dv[, k] * m0 * fac; mu0[, j] <- m0; mu1[, j] <- m1; deta_tot[, j] <- dt; dif[, j] <- rowSums(e[, j, , drop = FALSE]) - (m1 - m0) }
  ext <- !is.finite(rowSums(mu0)) | !is.finite(rowSums(mu1)) | rowSums(sweep(mu0, 2, 2 * Ymax, ">")) > 0 | rowSums(sweep(mu1, 2, 2 * Ymax, ">")) > 0
  err <- if (any(!ext)) max(abs(dif[!ext, , drop = FALSE]), na.rm = TRUE) else NA_real_   # identity checked on non-extreme rows; extreme rows (overflow) are flagged separately
  list(e = e, mu0 = mu0, mu1 = mu1, deta = deta_tot, identity_error = err, extreme = ext)
}
st19_rowcomp <- function(e) {   # e: n x 4 x nv signed component contributions; returns per-row per-predictor and compensation quantities
  nv <- dim(e)[3]; eH <- e[, 1, , drop = FALSE] + e[, 3, , drop = FALSE]; eF <- e[, 2, , drop = FALSE] + e[, 4, , drop = FALSE]; eH <- matrix(eH, dim(e)[1], nv); eF <- matrix(eF, dim(e)[1], nv); eN <- eF - eH; eA <- eF + eH
  Kw <- abs(eH) + abs(eF) - abs(eN); G <- rowSums(abs(eH) + abs(eF)); Kb <- rowSums(abs(eN)) - abs(rowSums(eN)); Kt <- G - abs(rowSums(eN)); list(eH = eH, eF = eF, eN = eN, eA = eA, Kw = Kw, Kw_sum = rowSums(Kw), Kb = Kb, Kt = Kt, G = G, identity_rows = abs(Kt - rowSums(Kw) - Kb) / pmax(1, G))
}
# ---- joint environmental support (occupied 4-d bins of cell-level standardised environment) ----
st19_support_fn <- function(p, vars, width = .75) { E <- p$env[, vars, drop = FALSE]; mu <- colMeans(E); sdv <- apply(E, 2, sd) + 1e-12
  key <- function(M) do.call(paste, c(lapply(seq_along(vars), function(j) floor((M[, j] - mu[j]) / sdv[j] / width)), sep = ",")); occ <- unique(key(E)); function(M) key(M) %in% occ }
st19_curves <- function(S, B, r, lagcat, ngrid = 15L, nrow_curve = 500L, min_common = 20L, min_share = .25) {
  p <- S$p; basis <- S$basis; vars <- basis$vars; z <- S$z; valid <- S$valid; d <- S$d; Y <- abs(z$phi[valid, , drop = FALSE]); Ymax <- apply(Y, 2, max); n <- length(valid)
  set.seed(19); take <- if (n > nrow_curve) sort(sample.int(n, nrow_curve)) else seq_len(n); rows <- valid[take]; Xrows <- d$x[rows, , drop = FALSE]; gE <- function(k, t) p$env[t[rows, k], vars, drop = FALSE]; Ea0 <- gE(1, z$a); Eb0 <- gE(2, z$a); Ea1 <- gE(1, z$b); Eb1 <- gE(2, z$b)
  sup <- st19_support_fn(p, vars); predict_cols <- function(Xm) st19_mu(Xm, B); curves <- list(); contr <- list(); status <- list()
  for (v in vars) { j <- match(v, vars); a0 <- Ea0[, j]; b0 <- Eb0[, j]; a1 <- Ea1[, j]; b1 <- Eb1[, j]; lo <- min(p$env[, v]); hi <- max(p$env[, v])
    P0 <- (a0 + b0) / 2; S0 <- abs(a0 - b0); P1 <- (a1 + b1) / 2; S1 <- abs(a1 - b1); dP <- P1 - P0; dS <- S1 - S0; o0 <- ifelse(a0 >= b0, 1, -1); o1 <- ifelse(a1 >= b1, 1, -1)
    quantity <- list(init_position = P0, init_spread = S0, change_position = dP, change_spread = dS)
    modify <- function(feat, g) switch(feat, init_position = { s <- g - P0; list(a0 + s, b0 + s, a1 + s, b1 + s, ok = rep(TRUE, n_rows)) }, init_spread = { s1 <- g + dS; list(P0 + o0 * g / 2, P0 - o0 * g / 2, P1 + o1 * s1 / 2, P1 - o1 * s1 / 2, ok = s1 >= 0 & g >= 0) },
      change_position = { s <- g - dP; list(a0, b0, a1 + s, b1 + s, ok = rep(TRUE, n_rows)) }, change_spread = { s1 <- S0 + g; list(a0, b0, P1 + o1 * s1 / 2, P1 - o1 * s1 / 2, ok = s1 >= 0) })
    n_rows <- length(rows)
    support_at <- function(feat, g) { m <- modify(feat, g); ok <- m$ok & Reduce(`&`, lapply(m[1:4], function(u) is.finite(u) & u >= lo & u <= hi)); if (!any(ok)) return(list(ok = ok, m = m))
      Ms <- list(cbind_set(Ea0, j, m[[1]]), cbind_set(Eb0, j, m[[2]]), cbind_set(Ea1, j, m[[3]]), cbind_set(Eb1, j, m[[4]])); ok <- ok & Reduce(`&`, lapply(Ms, function(M) { r_ <- rep(FALSE, nrow(M)); r_[ok] <- sup(M[ok, , drop = FALSE]); r_ })); list(ok = ok, m = m) }
    cbind_set <- function(M, j, x) { M[, j] <- x; M }
    predict_at <- function(feat, g, ref) { m <- modify(feat, g); f0 <- st18_feat(basis, v, Ea0[ref, , drop = FALSE], Eb0[ref, , drop = FALSE], m[[1]][ref], m[[2]][ref]); f1 <- st18_feat(basis, v, Ea1[ref, , drop = FALSE], Eb1[ref, , drop = FALSE], m[[3]][ref], m[[4]][ref]); Xm <- Xrows[ref, , drop = FALSE]
      Xm[, paste0(v, c(":P", ":S1", ":S2", ":S3", ":Q"))] <- f0; Xm[, paste0(v, c(":dP", ":dS1", ":dS2", ":dS3"))] <- f1[, 1:4] - f0[, 1:4]; predict_cols(Xm) }
    for (feat in names(quantity)) { qv <- quantity[[feat]]; qv <- qv[is.finite(qv)]; if (length(unique(round(qv, 8))) < 4) { status[[length(status) + 1]] <- data.table(study = r, lagcat = lagcat, variable = v, feature = feat, status = "unsupported: no gradient variation"); next }
      grid <- seq(quantile(qv, .05), quantile(qv, .95), length.out = ngrid); g25 <- quantile(qv, .25); g75 <- quantile(qv, .75)
      Sg <- sapply(grid, function(g) support_at(feat, g)$ok); s25 <- support_at(feat, g25)$ok; s75 <- support_at(feat, g75)$ok; idxs <- seq_along(grid); need <- max(min_common, ceiling(min_share * n_rows)); shortened <- FALSE
      repeat { common <- Reduce(`&`, c(lapply(idxs, function(k) Sg[, k]), list(s25, s75))); if (sum(common) >= need) break; if (length(idxs) <= 5) { common <- NULL; break }; idxs <- if (length(idxs) %% 2 == 0) idxs[-1] else idxs[-length(idxs)]; shortened <- TRUE }
      if (is.null(common)) { status[[length(status) + 1]] <- data.table(study = r, lagcat = lagcat, variable = v, feature = feat, status = "unsupported: too few common reference observations"); next }
      ref <- which(common); eff <- range(grid[idxs])
      for (gi in idxs) { M <- predict_at(feat, grid[gi], ref); D <- st18_derived(M); cm <- colMeans(M)
        curves[[length(curves) + 1]] <- data.table(study = r, lagcat = lagcat, variable = v, feature = feat, grid_index = gi, gradient_value = grid[gi] * st19_unit[v], unit = st19_ulab[v], n_reference = length(ref), n_candidate_rows = n_rows, gradient_shortened = shortened, extreme_flag = any(!is.finite(cm)) || any(cm > 2 * Ymax), t(colMeans(D))) }
      Ml <- predict_at(feat, g25, ref); Mh <- predict_at(feat, g75, ref); Dl <- colMeans(st18_derived(Ml)); Dh <- colMeans(st18_derived(Mh)); dd <- Dh - Dl
      contr[[length(contr) + 1]] <- data.table(study = r, lagcat = lagcat, variable = v, feature = feat, gradient_low = g25 * st19_unit[v], gradient_high = g75 * st19_unit[v], contrast_size = (g75 - g25) * st19_unit[v], unit = st19_ulab[v], n_reference = length(ref), n_candidate_rows = n_rows, gradient_shortened = shortened, effective_low = eff[1] * st19_unit[v], effective_high = eff[2] * st19_unit[v],
        dLH = dd["LH"], dLD = dd["LD"], dGH = dd["GH"], dGD = dd["GD"], dH = dd["H"], dF = dd["F"], dN = dd["F"] - dd["H"], dA = dd["F"] + dd["H"], extreme_flag = any(!is.finite(c(colMeans(Ml), colMeans(Mh)))) || any(c(colMeans(Ml), colMeans(Mh)) > 2 * Ymax))
      status[[length(status) + 1]] <- data.table(study = r, lagcat = lagcat, variable = v, feature = feat, status = if (shortened) "supported (gradient shortened)" else "supported") } }
  list(curves = rbindlist(curves, fill = TRUE), contrasts = rbindlist(contr, fill = TRUE), status = rbindlist(status, fill = TRUE))
}

# ---- one study: all temporal contrasts ----
st19_dyn_table <- function(z, study, lagcat) {
  tb <- st17_table(z, study, 2L); tb[, c("H", "F") := .(-(LH + GH), LD + GD)]; tb[, c("N", "A") := .(F - H, F + H)]; tb[, K := A - abs(N)]; tb[, C := ifelse(A > 1e-12, K / A, NA_real_)]
  con <- tb[, .(n_combos = .N, initial = initial[1], final = final[1], lag = lag[1], LH = mean(LH, na.rm = TRUE), LD = mean(LD, na.rm = TRUE), GH = mean(GH, na.rm = TRUE), GD = mean(GD, na.rm = TRUE), D0 = mean(D0, na.rm = TRUE), zero_sharing = mean(Z0 == 0, na.rm = TRUE), mean_K_comb = mean(K, na.rm = TRUE), mean_A_comb = mean(A, na.rm = TRUE), mean_C_comb = mean(C, na.rm = TRUE)), period]
  con[, c("H", "F") := .(-(LH + GH), LD + GD)]; con[, c("N", "A") := .(F - H, F + H)]; con[, K := A - abs(N)]; con[, C := ifelse(A > 1e-12, K / A, NA_real_)]; con[, `:=`(study = study, lagcat = lagcat)]; con
}
st19_contrib_tables <- function(r, lagcat, S, B, vars, rows_ok = NULL) {
  X <- S$d$x[S$valid, , drop = FALSE]; Y <- abs(S$z$phi[S$valid, , drop = FALSE]); per <- S$z$rows$period[S$valid]; if (!is.null(rows_ok)) { X <- X[rows_ok, , drop = FALSE]; Y <- Y[rows_ok, , drop = FALSE]; per <- per[rows_ok] }
  tr <- st19_traj(X, B, vars, apply(Y, 2, max)); rc <- st19_rowcomp(tr$e); nv <- length(vars); Hobs <- Y[, 1] + Y[, 3]; Fobs <- Y[, 2] + Y[, 4]
  # zero (no-change) reference support: zero within the observed range of every temporal-change feature of the variable
  chg <- grep(":(dP|dS[123])$", colnames(X), value = TRUE); zero_ok <- sapply(vars, function(v) { cc <- grep(paste0("^", v, ":"), chg, value = TRUE); all(apply(X[, cc, drop = FALSE], 2, function(u) min(u) <= 0 && max(u) >= 0)) })
  dt <- data.table(period = per, ext = tr$extreme, Hobs = Hobs, Fobs = Fobs, Kw_sum = rc$Kw_sum, Kb = rc$Kb, Kt = rc$Kt, G = rc$G)
  for (k in seq_len(nv)) { dt[[paste0("eH_", vars[k])]] <- rc$eH[, k]; dt[[paste0("eF_", vars[k])]] <- rc$eF[, k]; dt[[paste0("eN_", vars[k])]] <- rc$eN[, k]; dt[[paste0("eA_", vars[k])]] <- rc$eA[, k]; dt[[paste0("Kw_", vars[k])]] <- rc$Kw[, k]
    for (j in 1:4) dt[[paste0("e", c("LH", "LD", "GH", "GD")[j], "_", vars[k])]] <- tr$e[, j, k] }
  # combination-level summaries per variable (observed_environmental_contributions)
  obs <- rbindlist(lapply(vars, function(v) { g <- function(n) dt[[paste0(n, "_", v)]]; w <- 1
    data.table(study = r, lagcat = lagcat, variable = v, n_combinations = nrow(dt), mean_eH = mean(g("eH")), mean_eF = mean(g("eF")), mean_eN = mean(g("eN")), mean_eA = mean(g("eA")), mean_abs_eH = mean(abs(g("eH"))), mean_abs_eF = mean(abs(g("eF"))), mean_abs_eN = mean(abs(g("eN"))), mean_K_within = mean(g("Kw")),
      share_eH_pos = mean(g("eH") > 0), share_eF_pos = mean(g("eF") > 0), share_eN_pos = mean(g("eN") > 0), mean_eLH = mean(g("eLH")), mean_eLD = mean(g("eLD")), mean_eGH = mean(g("eGH")), mean_eGD = mean(g("eGD")), share_extreme_rows = mean(dt$ext), reference_zero_supported = zero_ok[[v]]) }))
  # regional (contrast-level) contributions
  reg <- rbindlist(lapply(unique(per), function(pp) { k <- dt[period == pp]; rbindlist(lapply(vars, function(v) data.table(study = r, lagcat = lagcat, period = pp, variable = v, n_combinations = nrow(k), E_LH = mean(k[[paste0("eLH_", v)]]), E_LD = mean(k[[paste0("eLD_", v)]]), E_GH = mean(k[[paste0("eGH_", v)]]), E_GD = mean(k[[paste0("eGD_", v)]]),
    E_H = mean(k[[paste0("eH_", v)]]), E_F = mean(k[[paste0("eF_", v)]]), E_N = mean(k[[paste0("eN_", v)]]), E_A = mean(k[[paste0("eA_", v)]]), observed_H = mean(k$Hobs), observed_F = mean(k$Fobs), observed_N = mean(k$Fobs - k$Hobs), observed_A = mean(k$Fobs + k$Hobs), share_extreme_rows = mean(k$ext)))) }))
  regc <- function(R) { EH <- R$E_H; EF <- R$E_F; EN <- EF - EH; Kw <- abs(EH) + abs(EF) - abs(EN); G <- sum(abs(EH) + abs(EF)); Kb <- sum(abs(EN)) - abs(sum(EN)); Kt <- G - abs(sum(EN)); list(Kw = sum(Kw), Kb = Kb, Kt = Kt, G = G, EN = sum(EN), identity = Kt - sum(Kw) - Kb) }
  comp <- rbindlist(lapply(unique(per), function(pp) { R <- reg[period == pp]; q <- regc(R); k <- dt[period == pp]; A_obs <- mean(k$Fobs + k$Hobs)
    data.table(study = r, lagcat = lagcat, level = "contrast", period = pp, n_combinations = nrow(k), K_within_predictors = q$Kw, K_between_predictors = q$Kb, K_total = q$Kt, G_env = q$G, net_env = q$EN, prop_within = if (is.finite(q$G) && q$G > 0) q$Kw / q$G else NA_real_, prop_between = if (is.finite(q$G) && q$G > 0) q$Kb / q$G else NA_real_, prop_total = if (is.finite(q$G) && q$G > 0) q$Kt / q$G else NA_real_,
      K_total_mean_within_combinations = mean(k$Kt), G_env_mean_combinations = mean(k$G), prop_total_mean_within_combinations = if (is.finite(mean(k$G)) && mean(k$G) > 0) mean(k$Kt) / mean(k$G) else NA_real_, K_among_combinations = q$Kt - mean(k$Kt), observed_A = A_obs, observed_N = mean(k$Fobs - k$Hobs), negligible = isTRUE(q$G < 0.05 * A_obs), identity_error = q$identity / max(1, q$G)) }))
  # study level (equal weight over contrasts)
  RS <- reg[, .(E_H = mean(E_H), E_F = mean(E_F), E_N = mean(E_N), E_A = mean(E_A), observed_H = mean(observed_H), observed_F = mean(observed_F), observed_N = mean(observed_N), observed_A = mean(observed_A)), variable]; q <- regc(RS); cc <- comp[level == "contrast"]
  A_obs <- RS$observed_A[1]; stu <- data.table(study = r, lagcat = lagcat, level = "study", period = NA_integer_, n_combinations = sum(cc$n_combinations), K_within_predictors = q$Kw, K_between_predictors = q$Kb, K_total = q$Kt, G_env = q$G, net_env = q$EN, prop_within = if (is.finite(q$G) && q$G > 0) q$Kw / q$G else NA_real_, prop_between = if (is.finite(q$G) && q$G > 0) q$Kb / q$G else NA_real_, prop_total = if (is.finite(q$G) && q$G > 0) q$Kt / q$G else NA_real_,
    K_total_mean_within_combinations = mean(cc$K_total_mean_within_combinations), G_env_mean_combinations = mean(cc$G_env_mean_combinations), prop_total_mean_within_combinations = mean(cc$K_total_mean_within_combinations) / mean(cc$G_env_mean_combinations), K_among_combinations = mean(cc$K_total) - mean(cc$K_total_mean_within_combinations), K_among_contrasts = q$Kt - mean(cc$K_total), observed_A = A_obs, observed_N = mean(cc$observed_N), negligible = isTRUE(q$G < 0.05 * A_obs), identity_error = q$identity / max(1, q$G))
  # predictor pairs (study level)
  prs <- t(combn(vars, 2)); pair <- rbindlist(lapply(seq_len(nrow(prs)), function(i) { a <- RS[variable == prs[i, 1]]; b <- RS[variable == prs[i, 2]]; data.table(study = r, lagcat = lagcat, predictor_1 = prs[i, 1], predictor_2 = prs[i, 2], E_N_1 = a$E_N, E_N_2 = b$E_N, E_H_1 = a$E_H, E_F_1 = a$E_F, E_H_2 = b$E_H, E_F_2 = b$E_F, opposing_net = a$E_N * b$E_N < 0, K_pair = abs(a$E_N) + abs(b$E_N) - abs(a$E_N + b$E_N), G_pair = abs(a$E_H) + abs(a$E_F) + abs(b$E_H) + abs(b$E_F), observed_A = A_obs) })); pair[, negligible := G_pair < 0.05 * observed_A]
  list(obs = obs, reg = reg, comp = rbind(comp, stu, fill = TRUE), pair = pair, identity = c(response = tr$identity_error, compensation = if (any(!tr$extreme)) max(rc$identity_rows[!tr$extreme], na.rm = TRUE) else NA_real_, regional = max(abs(comp$identity_error), abs(stu$identity_error), na.rm = TRUE)), extreme_rows = sum(tr$extreme), n_rows = nrow(dt), zero_ok = zero_ok)
}
st19_run <- function(r, inp, ct, devprev, budget = 300L) {
  x <- inp[[r]]; p <- st17_p(x, TRUE); out <- list(study = r); if (is.null(p) || !ncol(p$env)) { out$fail <- "no complete environment"; return(out) }
  coords <- x$coords[p$sites, , drop = FALSE]; vars <- colnames(p$env); specs <- c(annual = 1, `5-year` = 5, `10-year` = 10); elig <- list(); acc <- function(nm, v) out[[nm]] <<- c(out[[nm]], list(v)); S10 <- NULL; B10 <- NULL
  for (lc in names(specs)) {
    z <- st17_data(p, 2L, specs[[lc]], budget); if (is.null(z)) { elig[[lc]] <- data.table(study = r, lagcat = lc, contrasts = 0L, combinations = 0L, valid = 0L, model = "none", note = "no matched contrasts with two cells at both endpoints"); next }
    acc("dyn", st19_dyn_table(z, r, lc)); acc("env", st19_envchange(p, z, r, lc)); S <- tryCatch(st19_prepare(p, z, coords), error = function(e) NULL)
    if (is.null(S) || length(S$valid) < 10) { elig[[lc]] <- data.table(study = r, lagcat = lc, contrasts = length(unique(z$rows$period)), combinations = nrow(z$a), valid = length(S$valid), model = "none", note = "fewer than 10 valid combinations after environmental alignment"); next }
    Y <- abs(S$z$phi[S$valid, , drop = FALSE]); w <- S$w; Xv <- S$d$x[S$valid, , drop = FALSE]
    acc("params", rbindlist(lapply(vars, function(v) { jj <- match(v, S$basis$vars); if (is.na(jj)) return(NULL); sp <- S$basis$native$splines[[jj]]; kn <- attr(sp, "knots"); bk <- attr(sp, "Boundary.knots")
      rbind(data.table(parameter = c("env_center", "env_scale", "boundary_knot_low", "boundary_knot_high"), value = c(S$basis$native$center[[v]], S$basis$native$scale[[v]], bk[1], bk[2])), if (length(kn)) data.table(parameter = paste0("knot_", seq_along(kn)), value = as.numeric(kn)))[, `:=`(study = r, lagcat = lc, variable = v)] })))
    if (lc == "annual") { B <- st19_B_from_table(ct, r); if (is.null(B[[1]])) { elig[[lc]] <- data.table(study = r, lagcat = lc, contrasts = length(unique(z$rows$period)), combinations = nrow(z$a), valid = length(S$valid), model = "none", note = "no stored annual model"); next }
      mu <- st19_mu(Xv, B); dev_re <- sapply(1:4, function(j) st18_dev(Y[, j], mu[, j], w)); prev <- devprev[study == r & response_type == "component (Poisson deviance)"][match(c("LH", "LD", "GH", "GD"), response)]; chk <- max(abs(dev_re / prev$dev_full - 1))
      acc("dev", prev[, .(study, lagcat = lc, response_type, response, dev_null, dev_nuisance, dev_full, D2_full, D2_nuisance, D2_env, dD2_env)]); acc("derived", devprev[study == r & response_type == "derived (R2)", .(study, lagcat = lc, response_type, response, R2_full, R2_nuisance, dR2_env)])
      acc("diag", data.table(study = r, lagcat = lc, source = "reused from Phase XVII (stored coefficients, no refit)", n_rows = length(S$valid), n_contrasts = length(unique(S$z$rows$period[S$valid])), deviance_reproduction_max_rel_error = chk))
      acc("coefs", NULL); mdl <- "reused" } else {
      M <- st19_fit(S); B <- M$B; Xp <- M$X; ok <- !sapply(B, is.null)
      if (!all(ok)) { elig[[lc]] <- data.table(study = r, lagcat = lc, contrasts = length(unique(z$rows$period)), combinations = nrow(z$a), valid = length(S$valid), model = "none", note = "a component is zero in every valid combination"); next }
      muF <- sapply(1:4, function(j) M$fits[[j]]$full$mu); muN <- sapply(1:4, function(j) M$fits[[j]]$nuis$mu); n <- nrow(Xp); devl <- list(); diag <- list(); cf <- list()
      for (j in 1:4) { f0 <- M$fits[[j]]$null; fn <- M$fits[[j]]$nuis; ff <- M$fits[[j]]$full; cp <- c("LH", "LD", "GH", "GD")[j]; d0 <- st18_dev(Y[, j], f0$mu, w); dn <- st18_dev(Y[, j], fn$mu, w); df <- st18_dev(Y[, j], ff$mu, w)
        devl[[j]] <- data.table(study = r, lagcat = lc, response_type = "component (Poisson deviance)", response = cp, dev_null = d0, dev_nuisance = dn, dev_full = df, D2_full = 1 - df / d0, D2_nuisance = 1 - dn / d0, D2_env = 1 - df / dn, dD2_env = (1 - df / d0) - (1 - dn / d0))
        mk <- function(fit, pr, nm) data.table(study = r, lagcat = lc, source = "fitted (lambda = 0)", component = cp, model = nm, n_rows = n, n_contrasts = length(unique(S$z$rows$period[S$valid])), n_columns_fitted = if (is.null(pr)) 0L else length(pr$cols), rank = if (is.null(pr)) 1L else pr$rank, dropped_constant = if (is.null(pr)) "" else paste(pr$constant, collapse = ";"), dropped_redundant = if (is.null(pr)) "" else paste(pr$redundant, collapse = ";"),
          converged = fit$converged, max_score = fit$score, nonfinite_predictions = sum(!is.finite(fit$mu)), max_prediction_ratio = max(fit$mu) / max(Y[, j]), saturated = (if (is.null(pr)) 1L else pr$rank) >= n - 1L, low_df = n < 5 * (if (is.null(pr)) 1L else pr$rank))
        diag[[j]] <- rbind(mk(f0, NULL, "null"), mk(fn, M$pn, "nuisance"), mk(ff, M$pf, "full"))
        cfr <- function(fit, pr, nm) data.table(study = r, lagcat = lc, component = cp, model = nm, term = c("(Intercept)", pr$cols), coefficient = fit$b, column_center = c(NA_real_, unname(pr$center)), column_scale = c(NA_real_, unname(pr$scale)), status = "estimated")
        cdr <- function(pr, nm) { tt <- c(pr$constant, pr$redundant); if (!length(tt)) NULL else data.table(study = r, lagcat = lc, component = cp, model = nm, term = tt, coefficient = NA_real_, column_center = NA_real_, column_scale = NA_real_, status = c(rep("removed: constant", length(pr$constant)), rep("removed: exactly redundant", length(pr$redundant)))) }
        cf[[j]] <- rbind(cfr(ff, M$pf, "full"), cfr(fn, M$pn, "nuisance"), cdr(M$pf, "full"), cdr(M$pn, "nuisance"), fill = TRUE) }
      r2 <- function(obs, pred) 1 - sum(w * (obs - pred)^2) / sum(w * (obs - sum(w * obs))^2); Tt <- st18_derived(Y); Fm <- st18_derived(muF); Nm <- st18_derived(muN)
      acc("dev", rbindlist(devl)); acc("derived", rbindlist(lapply(c("H", "F", "A", "N"), function(k) data.table(study = r, lagcat = lc, response_type = "derived (R2)", response = k, R2_full = r2(Tt[, k], Fm[, k]), R2_nuisance = r2(Tt[, k], Nm[, k]), dR2_env = r2(Tt[, k], Fm[, k]) - r2(Tt[, k], Nm[, k]))))); acc("diag", rbindlist(diag)); acc("coefs", rbindlist(cf, fill = TRUE)); mdl <- "fitted" }
    if (lc == "10-year") { S10 <- S; B10 <- B }
    ct_ <- st19_contrib_tables(r, lc, S, B, vars); for (nm in c("obs", "reg", "comp", "pair")) acc(nm, ct_[[nm]]); cu <- tryCatch(st19_curves(S, B, r, lc), error = function(e) NULL); if (!is.null(cu)) { acc("curves", cu$curves); acc("contr", cu$contrasts); acc("cstatus", cu$status) }
    elig[[lc]] <- data.table(study = r, lagcat = lc, contrasts = length(unique(z$rows$period)), combinations = nrow(z$a), valid = length(S$valid), model = mdl, note = "", identity_response = ct_$identity[["response"]], identity_compensation = ct_$identity[["compensation"]], identity_regional = ct_$identity[["regional"]], extreme_rows = ct_$extreme_rows, extreme_row_share = ct_$extreme_rows / ct_$n_rows, zero_reference_supported_all = all(ct_$zero_ok))
  }
  # longest matched window (descriptive; model-based part only where the ten-year model supports it)
  win <- st19_window(p); if (!is.null(win)) { z0 <- st17_data(p, 2L, win$dur, budget)
    if (!is.null(z0)) { i <- which(z0$rows$initial == p$times[win$i] & z0$rows$final == p$times[win$j]); if (length(i)) { z <- st8_subset(z0, i); z$effort <- z0$effort[i, , drop = FALSE]; acc("dyn", st19_dyn_table(z, r, "longest")); acc("env", st19_envchange(p, z, r, "longest"))
      note <- "descriptive only"; modelled <- FALSE
      if (!is.null(S10) && !is.null(B10) && win$dur >= 10) { Sw <- tryCatch(st19_prepare(p, z, coords, basis = S10$basis), error = function(e) NULL)
        if (!is.null(Sw) && length(Sw$valid) >= 10) { Xt <- S10$d$x[S10$valid, , drop = FALSE]; Xw <- Sw$d$x[Sw$valid, , drop = FALSE]; chg <- grep(":(dP|dS[123])$", colnames(Xt), value = TRUE); inr <- rowSums(sapply(chg, function(cn) Xw[, cn] >= min(Xt[, cn]) & Xw[, cn] <= max(Xt[, cn]))) == length(chg)
          if (mean(inr) >= .7) { ctw <- st19_contrib_tables(r, "longest", Sw, B10, vars, rows_ok = which(inr)); for (nm in c("obs", "reg", "comp", "pair")) acc(nm, ctw[[nm]]); modelled <- TRUE; note <- sprintf("model-based contributions from the ten-year model on %.0f%% of combinations within its training range", 100 * mean(inr)) } else note <- sprintf("ten-year model does not support the longest interval (%.0f%% of combinations within training range)", 100 * mean(inr)) } }
      elig[["longest"]] <- data.table(study = r, lagcat = "longest", contrasts = 1L, combinations = nrow(z$a), valid = NA_integer_, model = if (modelled) "ten-year model applied" else "none", note = note, window_initial = p$times[win$i], window_final = p$times[win$j], window_duration = win$dur, window_matched_cells = win$m) } } }
  out$elig <- rbindlist(elig, fill = TRUE); out
}
