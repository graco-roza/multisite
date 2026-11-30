# Phase XIX: one joint model per dataset on all site-time pairs (q = 2), configuration of Phase VIII `st8_joint` (balanced weights, curvature, class-specific lag, haversine geography plus mean latitude/longitude),
# fitted once on every pair (enumerated where a comparison class fits the budget, uniform sample otherwise). In-sample, class-resolved explained variation and exact coalition accounting of the four environmental predictors.
# Frozen Phase VI-VIII functions (st6_combinations, st6_data, st6_basis, st6_design, st6_fit, st6_predict, st6_valid) are used unchanged.
suppressMessages(library(data.table))
st20_prepare <- function(p, coords, budget, seed = 20L) {
  obs <- seq_len(nrow(p$x)); comb <- st6_combinations(p, 2L, budget, st6_classes, obs = obs, seed = seed); z <- st6_data(p, comb, "incidence")
  basis <- st6_basis(p, obs, colnames(p$env)); d <- st6_design(p, z$idx, basis, 1, coords, "haversine", 1, FALSE, curvature = TRUE, lag_by_type = TRUE)
  xy <- coords[match(p$records$site, rownames(coords)), , drop = FALSE]; pos <- vapply(1:2, function(j) rowMeans(matrix(xy[z$idx, j], nrow(z$idx))), numeric(nrow(z$idx))); colnames(pos) <- c("mean_latitude", "mean_longitude")
  d$x <- cbind(d$x, pos); d$columns$group[d$columns$name == "space"] <- "geography"; d$columns <- rbind(d$columns, data.frame(name = colnames(pos), predictor = "", group = "geography"))
  list(p = p, comb = comb, z = z, basis = basis, d = d)
}
st20_shap <- function(V, m) { all <- 0:(2^m - 1); vapply(seq_len(m), function(j) { bit <- as.integer(2^(j - 1)); s <- all[bitwAnd(all, bit) == 0L]; size <- vapply(s, function(i) sum(as.logical(intToBits(i))), integer(1)); sum((V[s + bit + 1] - V[s + 1]) / (m * choose(m - 1, size))) }, numeric(1)) }
st20_run <- function(r, inp, budget = 30000L, lambda = 1e-4) {
  t0 <- Sys.time(); x <- inp[[r]]; p <- st17_p(x); if (is.null(p)) return(list(study = r, fail = "no usable site-years with complete environment"))
  coords <- x$coords[p$sites, , drop = FALSE]; S <- st20_prepare(p, coords, budget); z <- S$z; d <- S$d; vars <- colnames(p$env); m <- length(vars); masks <- 0:(2^m - 1); cols <- d$columns
  base <- cols$name[cols$group %in% c("nuisance", "geography")]; pcols <- function(vs) cols$name[cols$predictor %in% vs & cols$group != "deviation"]
  i <- st6_valid(z, d); y <- z$y; cl <- z$class; if (length(i) < 50) return(list(study = r, fail = "too few valid pairs"))
  fp <- function(columns) { f <- st6_fit(z, d, lambda, columns, "balanced"); list(mu = st6_predict(f, d), rank = f$prep$rank, ncol = length(f$columns)) }
  fits <- lapply(masks, function(k) fp(c(base, pcols(vars[as.logical(intToBits(k)[seq_len(m)])])))); mu <- sapply(fits, `[[`, "mu"); mu_int <- fp(character())$mu
  classes <- levels(droplevels(cl[i])); K <- length(classes); w <- 1 / K; cnt <- as.data.table(S$comb$counts)
  ic <- lapply(setNames(classes, classes), function(c) i[cl[i] == c]); ybar_c <- sapply(ic, function(ii) mean(y[ii])); ybar <- mean(ybar_c); var_c <- sapply(ic, function(ii) mean((y[ii] - mean(y[ii]))^2)); TV_c <- var_c + (ybar_c - ybar)^2; Vtot <- mean(TV_c)
  mse <- function(ii, m_) mean((y[ii] - m_[ii])^2); mse_c <- lapply(ic, function(ii) c(intercept = mse(ii, mu_int), sapply(seq_along(masks), function(k) mse(ii, mu[, k])))); nm <- c("intercept", paste0("mask", masks))
  tab <- rbindlist(lapply(classes, function(c) { mc <- mse_c[[c]]; n_tot <- cnt[class == c, possible]; exh <- cnt[class == c, exhaustive]
    data.table(study = r, class = c, pairs_used = length(ic[[c]]), pairs_total = n_tot, enumerated_all = exh, mean_D = ybar_c[[c]], var_D = var_c[[c]], total_var_about_pooled_mean = TV_c[[c]], mse_intercept = mc[1], mse_nuisance_geography = mc[2], mse_full = mc[length(mc)],
      R2_class_mean_within = 1 - mc[2] / var_c[[c]], R2_full_within = 1 - mc[length(mc)] / var_c[[c]], R2_env_increment_within = (mc[2] - mc[length(mc)]) / var_c[[c]],
      explained_total_nuis = w * (TV_c[[c]] - mc[2]) / Vtot, explained_total_full = w * (TV_c[[c]] - mc[length(mc)]) / Vtot, explained_total_env = w * (mc[2] - mc[length(mc)]) / Vtot, between_class_share = w * (ybar_c[[c]] - ybar)^2 / Vtot) }))
  study <- data.table(study = r, n_obs = nrow(p$x), n_sites = length(p$sites), n_times = length(unique(p$records$time)), n_vars = m, vars = paste(vars, collapse = "+"), balanced_total_var = Vtot, between_class_share = sum(tab$between_class_share), within_class_share = 1 - sum(tab$between_class_share),
    explained_nuis = sum(tab$explained_total_nuis), explained_full = sum(tab$explained_total_full), explained_env = sum(tab$explained_total_env), n_params_full = fits[[length(fits)]]$ncol, rank_full = fits[[length(fits)]]$rank, seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  # predictor accounting: exact Shapley on within-class gain in R2 (and on total explained), row-level signed Shapley contributions for direction
  Vcl <- function(c) (mse_c[[c]][2] - mse_c[[c]][-1][seq_along(masks)]) / var_c[[c]]; Vall <- Reduce(`+`, lapply(classes, function(c) w * (mse_c[[c]][2] - mse_c[[c]][-1][seq_along(masks)]))) / Vtot
  wt <- sapply(seq_len(m), function(j) { bit <- as.integer(2^(j - 1)); s <- masks[bitwAnd(masks, bit) == 0L]; size <- vapply(s, function(a) sum(as.logical(intToBits(a))), integer(1)); list(s = s, wt = 1 / (m * choose(m - 1, size))) }, simplify = FALSE)
  rowc <- lapply(seq_len(m), function(j) { bit <- as.integer(2^(j - 1)); Reduce(`+`, lapply(seq_along(wt[[j]]$s), function(a) wt[[j]]$wt[a] * (mu[, wt[[j]]$s[a] + bit + 1] - mu[, wt[[j]]$s[a] + 1]))) })
  ff <- st6_fit(z, d, lambda, c(base, pcols(vars)), "balanced"); bt <- st6_coefficients(ff); bt[!is.finite(bt)] <- 0; Xd <- d$x
  term <- function(v, pat) { cc <- intersect(grep(pat, names(bt), value = TRUE), colnames(Xd)); if (!length(cc)) rep(0, nrow(Xd)) else drop(Xd[, cc, drop = FALSE] %*% bt[cc]) }
  eta_s <- lapply(vars, function(v) term(v, paste0("^", v, ":S[123]$"))); eta_p <- lapply(vars, function(v) term(v, paste0("^", v, ":(P|Q)$")))
  qgap <- function(eta, u) { lo <- u <= quantile(u, .25); hi <- u >= quantile(u, .75); mean(eta[hi]) - mean(eta[lo]) }
  E <- p$env; a1 <- z$idx[, 1]; a2 <- z$idx[, 2]; sp <- function(u, v) if (length(u) > 5 && sd(u) > 0 && sd(v) > 0) suppressWarnings(cor(u, v, method = "spearman")) else NA_real_
  imp <- rbindlist(lapply(c(classes, "all"), function(c) { ii <- if (c == "all") i else ic[[c]]; Vc <- if (c == "all") Vall else Vcl(c); sh <- st20_shap(Vc, m); tot <- sum(sh); mabs <- sapply(seq_len(m), function(j) mean(abs(rowc[[j]][ii]))); 
    rbindlist(lapply(seq_len(m), function(j) { v <- vars[j]; dl <- abs(E[a1[ii], v] - E[a2[ii], v]); ps <- (E[a1[ii], v] + E[a2[ii], v]) / 2
      data.table(study = r, class = c, predictor = v, shapley = sh[j], shapley_share = if (is.finite(tot) && abs(tot) > 1e-12) sh[j] / tot else NA_real_, env_total_gain = tot, mean_abs_contribution = mabs[j], share_abs_contribution = mabs[j] / sum(mabs), mean_signed_contribution = mean(rowc[[j]][ii]),
        dir_spread = sp(eta_s[[j]][ii], dl), dir_position = sp(eta_p[[j]][ii], ps), spread_effect_logit = qgap(eta_s[[j]][ii], dl), position_effect_logit = qgap(eta_p[[j]][ii], ps), spread_term_sd = sd(eta_s[[j]][ii]), raw_spread_assoc = sp(y[ii], dl), raw_position_assoc = sp(y[ii], ps)) })) }))
  # nuisance accounting: exact Shapley over three groups (pair type, lag, geography) in a model without environment; value = class contribution to balanced explained variance
  ng <- list(pair_type = c("pi_temporal", "pi_mixed"), lag = c("time", "time_mixed"), geography = c("space", "mean_latitude", "mean_longitude")); gm <- 0:7
  nmu <- lapply(gm, function(k) { cc <- unlist(ng[as.logical(intToBits(k)[1:3])]); if (!length(cc)) mu_int else fp(intersect(cc, base))$mu })
  nv <- function(c, k) { ii <- ic[[c]]; w * (TV_c[[c]] - mean((y[ii] - nmu[[k + 1]][ii])^2)) / Vtot }; nv_all <- sapply(gm, function(k) sum(sapply(classes, nv, k = k))); nv_c <- lapply(classes, function(c) sapply(gm, function(k) nv(c, k)))
  nuis <- rbindlist(lapply(c(classes, "all"), function(c) { V <- if (c == "all") nv_all else nv_c[[which(classes == c)]]; V <- V - V[1]; sh <- st20_shap(V, 3); data.table(study = r, class = c, group = names(ng), shapley = sh, total = sum(sh), alone = V[c(2, 3, 5)], full_nuisance_check = V[8]) }))
  diag <- data.table(study = r, classes = paste(classes, collapse = "+"), pairs_valid = length(i), pairs_drawn = nrow(z$idx), additivity_error_all = abs(sum(st20_shap(Vall, m)) - tail(Vall, 1)), lambda = lambda, min_pred = min(mu[i]), max_pred = max(mu[i]))
  list(study = r, classes = tab, studytab = study, imp = imp, nuis = nuis, diag = diag)
}
