# Phase XVII wrappers. The frozen Phase VI-VIII functions (st8_data, st8_folds, st8_prep, st8_tune, st8_predict, st8_shapley) are used unchanged;
# these functions only keep per-coalition predictions and build derived responses from the four fitted component models.
suppressMessages(library(data.table))
st17_vars <- c("temperature", "precipitation", "woody", "human"); st17_resp <- c("LH", "LD", "GH", "GD", "H", "F", "N", "A")
st17_p <- function(inp, use_env = TRUE) {
  rec <- inp$records; rec$available <- 1L; E <- NULL
  if (use_env && length(inp$vars)) { E <- inp$env[, inp$vars, drop = FALSE]; rec$available <- as.integer(complete.cases(E)) }
  if (!any(rec$available == 1L)) return(NULL)
  p <- st5_input(rec[, c("site", "time", "available")], incidence = inp$X, env = E); ok <- which(rec$available == 1L)
  p$effort <- inp$effort[ok]; p$richness <- inp$richness[ok]; p
}
st17_effort <- function(p, a) { e <- matrix(p$effort[a], nrow(a)); m <- rowMeans(e); cbind(logE0 = log(m), cvE = ifelse(ncol(a) > 1, apply(e, 1, sd) / m, 0)) }
st17_data <- function(p, q, lag, budget, seed = 811L) {
  z <- tryCatch(st8_data(p, q, "change", "incidence", budget = budget, lag = lag, seed = seed), error = function(e) NULL)
  if (is.null(z) || !nrow(z$a)) return(NULL)
  ef0 <- st17_effort(p, z$a); ef1 <- st17_effort(p, z$b); z$effort <- cbind(ef0, dlogE = ef1[, "logE0"] - ef0[, "logE0"])
  z$identity_error <- suppressWarnings(max(abs(z$y - z$baseline - rowSums(z$phi)), na.rm = TRUE)); z
}
st17_table <- function(z, study, q) {
  e <- z$endpoints; data.table(study = study, q = q, period = z$rows$period, initial = z$rows$initial, final = z$rows$final, lag = z$rows$lag,
    LH = z$phi[, 1], LD = z$phi[, 2], GH = z$phi[, 3], GD = z$phi[, 4], D0 = e[, "D0"], D1 = e[, "D1"], Z0 = e[, "Z0"], alpha0 = e[, "alpha0"],
    logE0 = z$effort[, "logE0"], dlogE = z$effort[, "dlogE"], cvE = z$effort[, "cvE"])
}
st17_metrics_row <- function(H, F) { N <- F - H; A <- F + H; K <- A - abs(N); list(H = H, F = F, N = N, A = A, K = K, C = ifelse(A > 1e-12, K / A, NA_real_), B = ifelse(A > 1e-12, N / A, NA_real_)) }
st17_lagcat <- function(l) cut(l, c(0, 1.5, 3.5, 7.5, Inf), labels = c("annual", "2-3", "4-7", "8+"))
# fold-level weighted statistics
.w <- function(w) w / sum(w)
.wcov <- function(x, y, w) { w <- .w(w); sum(w * (x - sum(w * x)) * (y - sum(w * y))) }

st17_addeff <- function(d, p) {
  ec <- function(u) { e0 <- st17_effort(p, u$a); e1 <- st17_effort(p, u$b); cbind(logE0 = e0[, "logE0"], dlogE = e1[, "logE0"] - e0[, "logE0"], cvE = e0[, "cvE"]) }
  d$a$x <- cbind(d$a$x, ec(d$tr)); d$b$x <- cbind(d$b$x, ec(d$te))
  d$a$columns <- rbind(d$a$columns, data.frame(name = c("logE0", "dlogE", "cvE"), predictor = "", group = "nuisance"))
  ki <- is.finite(rowSums(d$a$x[d$i, c("logE0", "dlogE", "cvE"), drop = FALSE])); kj <- is.finite(rowSums(d$b$x[d$j, c("logE0", "dlogE", "cvE"), drop = FALSE]))
  d$training <- d$training[ki]; d$i <- d$i[ki]; d$testing <- d$testing[kj]; d$j <- d$j[kj]; d
}

# Same exact Shapley formula as the frozen st8_shapley, but reports (instead of stopping on) a failed additivity check, which happens only when a coalition loss is astronomically large.
st17_shapley <- function(score, feature) {
  m <- length(feature); all <- 0:(2^m - 1)
  rbindlist(lapply(split(score, interaction(score$model, score$component, drop = TRUE)), function(x) {
    loss <- vapply(all, function(s) mean(x$loss[x$mask == s]), numeric(1))
    V <- if (!is.finite(loss[1]) || loss[1] <= 1e-14) rep(NA_real_, length(all)) else 1 - loss / loss[1]
    psi <- vapply(seq_len(m), function(j) { bit <- as.integer(2^(j - 1)); s <- all[bitwAnd(all, bit) == 0L]; size <- vapply(s, function(i) sum(as.logical(intToBits(i))), integer(1)); sum((V[s + bit + 1] - V[s + 1]) / (m * choose(m - 1, size))) }, numeric(1))
    err <- if (all(is.finite(psi))) abs(sum(psi) - tail(V, 1)) / max(1, abs(tail(V, 1))) else NA_real_
    data.table(model = x$model[1], component = x$component[1], feature, importance = psi, skill = tail(V, 1), rank = rank(-psi, na.last = "keep"), additivity_error = err)
  }))
}
st17_fit <- function(p, z, coords, method = "temporal", site_blocks = NULL, blocks = 3L, grid = c(.0001, .01, 1), geography = TRUE, effort = FALSE) {
  folds <- st8_folds(p, z, method, blocks, site_blocks, coords, FALSE, "dynamic"); if (!length(folds)) return(NULL)
  vars <- colnames(p$env); gv <- setNames(as.list(vars), vars)
  tg <- c(init_position = ":(P|Q)$", init_spread = ":S[123]$", change_position = ":dP$", change_spread = ":dS[123]$")
  zs <- sapply(vars, function(v) { s <- p$env[, v]; (s - mean(s)) / (sd(s) + 1e-12) }); if (!is.matrix(zs)) zs <- matrix(zs, ncol = length(vars), dimnames = list(NULL, vars))
  raw <- function(a, v) { m <- matrix(zs[a, v], nrow(a)); P <- rowSums(m); S <- if (ncol(a) > 1) apply(m, 1, function(r) mean(dist(r))) else 0; cbind(P, S) }
  out <- list()
  for (d in folds) {
    if (effort) { d <- st17_addeff(d, p); d$inner <- lapply(d$inner, st17_addeff, p) }
    meta <- d$a$columns; geom <- meta$name[meta$group == "geography"]; base <- meta$name[meta$group == "nuisance"]; envc <- meta$name[meta$predictor != ""]
    nuis <- c(base, if (geography) geom); full <- c(nuis, envc); tune <- tryCatch(st8_tune(d, full, grid), error = function(e) NULL); if (is.null(tune)) next
    one <- function(cols) { a <- st8_prep(d, c(nuis, cols)); list(a = a, pr = st8_predict(a, tune, "dynamic")) }
    vm <- lapply(0:(2^length(gv) - 1), function(i) { v <- unlist(gv[as.logical(intToBits(i)[seq_along(gv)])]); one(meta$name[meta$predictor %in% v & meta$predictor != ""]) })
    tm <- lapply(0:(2^length(tg) - 1), function(i) { g <- tg[as.logical(intToBits(i)[seq_along(tg)])]; one(unlist(lapply(g, function(r) envc[grepl(r, envc)]))) })
    ref <- vm[[length(vm)]]$a; jj <- d$j; tt <- d$testing
    dB <- d$b$x[jj, , drop = FALSE]; ex <- d$b$extrapolation[jj]
    ch <- lapply(vars, function(v) { rr <- raw(z$a[tt, , drop = FALSE], v); r1 <- raw(z$b[tt, , drop = FALSE], v)
      list(dP_raw = r1[, 1] - rr[, 1], dS_raw = r1[, 2] - rr[, 2], dP_spline = if (paste0(v, ":dP") %in% colnames(dB)) dB[, paste0(v, ":dP")] else rep(NA_real_, length(jj)),
           dS_spline = if (any(paste0(v, ":dS", 1:3) %in% colnames(dB))) rowSums(dB[, intersect(paste0(v, ":dS", 1:3), colnames(dB)), drop = FALSE]) else rep(NA_real_, length(jj))) }); names(ch) <- vars
    out[[d$label]] <- list(label = d$label, u = ref$u, Yt = ref$Yt, D0 = ref$D0, ids = tt, extrap = ex, change = ch, Z0 = z$endpoints[tt, "Z0"], period = z$rows$period[tt], lag = z$rows$lag[tt], sites = z$rows$sites[tt],
      var = lapply(vm, function(m) list(ind = m$pr$independent, rec = m$pr$reconciled)), term = lapply(tm, function(m) list(ind = m$pr$independent, rec = m$pr$reconciled)),
      lambda = tune$common, inner = tune$inner, columns = ref$columns, vars_used = unique(meta$predictor[meta$predictor != ""])) }
  out
}
.resp <- function(M) { M <- abs(M); H <- M[, 1] + M[, 3]; F <- M[, 2] + M[, 4]; cbind(LH = M[, 1], LD = M[, 2], GH = M[, 3], GD = M[, 4], H = H, F = F, N = F - H, A = F + H) }
st17_metrics <- function(fits, which = "ind", vars) {
  if (!length(fits)) return(NULL); m <- length(vars); nm <- 2^m; tg <- c("init_position", "init_spread", "change_position", "change_spread")
  rows <- list(); sc <- list(); stc <- list(); drop_n <- 0; tot_n <- 0
  for (f in fits) { P <- lapply(f$var, `[[`, which); Pt <- lapply(f$term, `[[`, which)
    okrow <- Reduce(`&`, lapply(c(P, Pt), function(x) if (is.matrix(x)) is.finite(rowSums(x)) else rep(FALSE, nrow(f$Yt)))) & is.finite(rowSums(f$Yt)); tot_n <- tot_n + length(okrow); drop_n <- drop_n + sum(!okrow)
    if (sum(okrow) < 2) next; w <- .w(f$u[okrow]); T <- .resp(f$Yt)[okrow, , drop = FALSE]
    for (i in seq_len(nm) - 1L) { R <- .resp(P[[i + 1]][okrow, , drop = FALSE]); sc[[length(sc) + 1]] <- data.table(fold = f$label, mask = i, component = st17_resp, loss = colSums((T - R)^2 * w)) }
    for (i in seq_len(nm) - 1L) { R <- .resp(Pt[[i + 1]][okrow, , drop = FALSE]); stc[[length(stc) + 1]] <- data.table(fold = f$label, mask = i, component = st17_resp, loss = colSums((T - R)^2 * w)) }
    r0 <- .resp(P[[1]][okrow, , drop = FALSE]); r1 <- .resp(P[[nm]][okrow, , drop = FALSE])
    # prediction-scale signed Shapley contributions from the same coalitions
    comp <- lapply(P, function(x) abs(x[okrow, , drop = FALSE])); psi <- array(0, c(sum(okrow), m, 4)); for (j in seq_len(m)) { bit <- 2^(j - 1); for (s in (seq_len(nm) - 1L)[bitwAnd(seq_len(nm) - 1L, bit) == 0L]) { sz <- sum(as.logical(intToBits(s))); wt <- 1 / (m * choose(m - 1, sz)); psi[, j, ] <- psi[, j, ] + wt * (comp[[s + bit + 1]] - comp[[s + 1]]) } }
    idn <- max(abs(apply(psi, c(1, 3), sum) - (comp[[nm]] - comp[[1]])))
    rows[[length(rows) + 1]] <- list(w = w / length(fits), T = T, r0 = r0, r1 = r1, psi = psi, idn = idn, ids = f$ids[okrow], period = f$period[okrow], lag = f$lag[okrow], Z0 = f$Z0[okrow], extrap = f$extrap[okrow],
      change = lapply(f$change, function(l) lapply(l, function(x) x[okrow])), D0 = f$D0[okrow], pred_ind_end = f$D0[okrow] + rowSums(P[[nm]][okrow, , drop = FALSE]), sites = f$sites[okrow]) }
  if (!length(rows)) return(NULL)
  S <- rbindlist(sc); Sg <- rbindlist(stc)
  shap <- function(S, feat, model) { x <- as.data.frame(S); x$model <- model; st17_shapley(x, feat) }
  imp_var <- shap(S, vars, "independent"); imp_term <- shap(Sg, tg, "independent")
  mse <- S[, .(mse0 = mean(loss[mask == 0]), mse_full = mean(loss[mask == nm - 1])), component][, `:=`(skill = 1 - mse_full / mse0, mse_reduction = mse0 - mse_full)]
  cat_ <- function(x) do.call(rbind, x)
  W <- unlist(lapply(rows, `[[`, "w")); T <- cat_(lapply(rows, `[[`, "T")); R0 <- cat_(lapply(rows, `[[`, "r0")); R1 <- cat_(lapply(rows, `[[`, "r1")); PSI <- do.call(abind_, lapply(rows, `[[`, "psi"))
  list(W = W, T = T, R0 = R0, R1 = R1, PSI = PSI, importance_var = imp_var, importance_term = imp_term, performance = mse, identity_error = max(sapply(rows, `[[`, "idn")), dropped = drop_n / tot_n,
       period = unlist(lapply(rows, `[[`, "period")), lag = unlist(lapply(rows, `[[`, "lag")), Z0 = unlist(lapply(rows, `[[`, "Z0")), extrap = unlist(lapply(rows, `[[`, "extrap")), D0 = unlist(lapply(rows, `[[`, "D0")),
       pred_end = unlist(lapply(rows, `[[`, "pred_ind_end")), sites = unlist(lapply(rows, `[[`, "sites"), recursive = FALSE),
       change = setNames(lapply(vars, function(v) setNames(lapply(c("dP_raw", "dS_raw", "dP_spline", "dS_spline"), function(tt) unlist(lapply(rows, function(r) r$change[[v]][[tt]]))), c("dP_raw", "dS_raw", "dP_spline", "dS_spline"))), vars))
}
abind_ <- function(...) { a <- list(...); d <- dim(a[[1]]); n <- sum(sapply(a, function(x) dim(x)[1])); out <- array(0, c(n, d[2], d[3])); k <- 0; for (x in a) { out[k + seq_len(dim(x)[1]), , ] <- x; k <- k + dim(x)[1] }; out }

# ---- study-level summary tables from one fit ----
.wm <- function(x, w) { k <- is.finite(x) & is.finite(w); if (!any(k)) NA_real_ else sum(w[k] * x[k]) / sum(w[k]) }
st17_diag <- function(fits, vars) {
  nm <- 2^length(vars); ch <- lapply(fits, function(f) { a <- f$var[[nm]]$ind; b <- f$var[[nm]]$rec; w <- .w(f$u); end <- f$D0 + rowSums(a)
    c(rec_unavailable = .wm(!is.finite(rowSums(b)), w), rec_abs_change = .wm(rowSums(abs(a - b)), w), end_violation = .wm(end < 0 | end > 1, w), n = length(w), lambda = f$lambda) })
  ch <- do.call(rbind, ch); data.table(rec_unavailable = mean(ch[, "rec_unavailable"]), rec_abs_change = mean(ch[, "rec_abs_change"], na.rm = TRUE), endpoint_violation = mean(ch[, "end_violation"]), lambda_mean = mean(ch[, "lambda"]), folds = nrow(ch))
}
st17_summarise <- function(m, study, q, vars, prediction, label = "") {
  if (is.null(m)) return(NULL); W <- .w(m$W); key <- data.table(study = study, q = q, prediction = prediction, run = label)
  perf <- cbind(key, m$performance[, .(response = component, mse_nuisance = mse0, mse_full, skill, mse_reduction)])
  ncell <- length(unique(unlist(m$sites))); diag <- data.table(n_test = length(W), n_contrasts = length(unique(m$period)), n_cells = ncell, zero_sharing = .wm(m$Z0 == 0, W), dropped_share = m$dropped, extrapolated_share = .wm(m$extrap, W), shapley_identity_error = m$identity_error)
  perf <- cbind(perf, diag[rep(1, nrow(perf))])
  iv <- cbind(key, level = "variable", as.data.table(m$importance_var)[, .(response = component, feature, importance, skill_full = skill, additivity_error)]); it <- cbind(key, level = "term", as.data.table(m$importance_term)[, .(response = component, feature, importance, skill_full = skill, additivity_error)])
  PSI <- m$PSI; sg <- rbindlist(lapply(seq_along(vars), function(j) { pH <- PSI[, j, 1] + PSI[, j, 3]; pF <- PSI[, j, 2] + PSI[, j, 4]; pN <- pF - pH; pA <- pF + pH; Kv <- abs(pH) + abs(pF) - abs(pN); den <- abs(pH) + abs(pF)
    both <- pH != 0 & pF != 0; mh <- .wm(pH, W); mf <- .wm(pF, W)
    cbind(key, data.table(predictor = vars[j], mean_abs_H = .wm(abs(pH), W), mean_abs_F = .wm(abs(pF), W), mean_abs_N = .wm(abs(pN), W), mean_abs_A = .wm(abs(pA), W), mean_H = mh, mean_F = mf, mean_N = .wm(pN, W), cov_HF = .wcov(pH, pF, W), cor_HF = suppressWarnings(.wcov(pH, pF, W) / sqrt(.wcov(pH, pH, W) * .wcov(pF, pF, W))),
      mean_K = .wm(Kv, W), C_weighted = sum(W * Kv) / sum(W * den), C_rowmean = .wm(ifelse(den > 1e-12, Kv / den, NA_real_), W), share_same_sign = .wm((pH * pF > 0)[both], W[both]), share_opposing = .wm((pH * pF < 0)[both], W[both]),
      direction = if (is.na(mh) || is.na(mf)) NA_character_ else if (mh >= 0 && mf >= 0) "H up, F up" else if (mh < 0 && mf < 0) "H down, F down" else if (mh >= 0) "H up, F down" else "H down, F up")) }))
  eH <- m$R1[, "H"] - m$R0[, "H"]; eF <- m$R1[, "F"] - m$R0[, "F"]; eN <- eF - eH; eA <- eF + eH; Ke <- abs(eH) + abs(eF) - abs(eN); den <- abs(eH) + abs(eF); rm <- function(x) sqrt(.wm(x^2, W)); mfull <- setNames(m$performance$mse_full, m$performance$component)
  cv <- function(a, b) .wcov(a, b, W)
  ce <- cbind(key, data.table(mean_K_env = .wm(Ke, W), C_env_weighted = sum(W * Ke) / sum(W * den), C_env_rowmean = .wm(ifelse(den > 1e-12, Ke / den, NA_real_), W), var_eH = cv(eH, eH), var_eF = cv(eF, eF), cov_eHeF = cv(eH, eF), var_eN = cv(eN, eN), var_eA = cv(eA, eA),
    identity_N = cv(eN, eN) - (cv(eF, eF) + cv(eH, eH) - 2 * cv(eF, eH)), identity_A = cv(eA, eA) - (cv(eF, eF) + cv(eH, eH) + 2 * cv(eF, eH)), obs_cov_HF = cv(m$T[, "H"], m$T[, "F"]), obs_cor_HF = cv(m$T[, "H"], m$T[, "F"]) / sqrt(cv(m$T[, "H"], m$T[, "H"]) * cv(m$T[, "F"], m$T[, "F"])),
    pred_cov_HF = cv(m$R1[, "H"], m$R1[, "F"]), rms_eH = rm(eH), rms_eF = rm(eF), rms_eN = rm(eN), rms_eA = rm(eA), rmse_H = sqrt(mfull["H"]), rmse_F = sqrt(mfull["F"]), rmse_N = sqrt(mfull["N"]), rmse_A = sqrt(mfull["A"]),
    share_e_opposing = .wm((eH * eF < 0), W), n_test = length(W)))
  ct <- rbindlist(lapply(seq_along(vars), function(j) { v <- vars[j]; pH <- PSI[, j, 1] + PSI[, j, 3]; pF <- PSI[, j, 2] + PSI[, j, 4]; pN <- pF - pH
    rbindlist(lapply(c("dP_raw", "dS_raw", "dP_spline", "dS_spline"), function(t) { x <- m$change[[v]][[t]]; ok <- is.finite(x) & !m$extrap; if (sum(ok) < 20 || length(unique(x[ok])) < 5) return(NULL)
      br <- unique(quantile(x[ok], seq(0, 1, .2))); if (length(br) < 3) return(NULL); b <- cut(x, br, include.lowest = TRUE, labels = FALSE)
      bins <- rbindlist(lapply(sort(unique(b[ok])), function(k) { i <- ok & b == k & !is.na(b); data.table(bin = k, n = sum(i), mean_change = .wm(x[i], W[i]), psi_H = .wm(pH[i], W[i]), psi_F = .wm(pF[i], W[i]), psi_N = .wm(pN[i], W[i])) }))
      lo <- ok & x <= quantile(x[ok], .25); hi <- ok & x >= quantile(x[ok], .75)
      rbind(cbind(key, predictor = v, term = t, bins[, .(bin = as.character(bin), n, mean_change, psi_H, psi_F, psi_N)]),
            cbind(key, predictor = v, term = t, data.table(bin = "Q75-Q25", n = sum(lo) + sum(hi), mean_change = .wm(x[hi], W[hi]) - .wm(x[lo], W[lo]), psi_H = .wm(pH[hi], W[hi]) - .wm(pH[lo], W[lo]), psi_F = .wm(pF[hi], W[hi]) - .wm(pF[lo], W[lo]), psi_N = .wm(pN[hi], W[hi]) - .wm(pN[lo], W[lo]))))
    })) }))
  list(skill = perf, importance = rbind(iv, it), signed = sg, cancel = ce, contrasts = ct)
}
