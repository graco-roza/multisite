#' Environmental contributions to homogenisation and differentiation along observed change
#'
#' Allocates, **exactly**, the change in each of the four fitted parts (`LH`, `LD`, `GH`, `GD`) to the observed environmental changes of each predictor, and measures how much those contributions
#' cancel each other. For every combination the model is evaluated twice: `E1` with the observed environmental changes, and `E0` where the initial conditions are kept at both dates (all changes in
#' position and spread set to zero), with the initial dissimilarity, richness, geography, elapsed time and the initial environmental features held fixed. For part `j` and predictor `v`, the log-link
#' predictor changes by `d_jv` (the sum over the change features of `v` of coefficient x feature) and
#' `e_jv = mu_j(E0) * d_jv * expm1(d_j) / d_j`, with `d_j = sum_v d_jv` (the continuous limit is used when `d_j` is close to zero), so that
#' `sum_v e_jv = mu_j(E1) - mu_j(E0)` exactly. Contributions to the derived quantities follow: `e_H = e_LH + e_GH` (in magnitude), `e_F = e_LD + e_GD`, `e_N = e_F - e_H`, `e_A = e_F + e_H`.
#'
#' Compensation is described at three levels. **Within a predictor** a predictor can push homogenisation and differentiation at once: `K_within = |e_H| + |e_F| - |e_N|`.
#' **Between predictors** predictors can push in opposite directions: `K_between = sum |e_N| - |sum e_N|`. The total, `K_total = sum(|e_H| + |e_F|) - |sum e_N|`, is the sum of the two,
#' `K_total = sum K_within + K_between` (checked). They are reported per combination, per pair of dates (from the mean over combinations) and for the whole set of sites (the equal-weight mean over pairs of dates),
#' as absolute amounts and as proportions of the gross environmental contribution `G_env = sum(|e_H| + |e_F|)`. The difference between levels separates cancellation among combinations and among pairs of dates.
#' A case is `negligible` when `G_env` is under 5% of the observed gross change `A` of the same contrast.
#'
#' Predictors that do not change through time have no change features and contribute exactly zero: they explain context (see [st_response()]), not change. These are fitted contributions along
#' a straight path in feature space, not causal effects and not predictive importance.
#'
#' @param model An `st_change_model`.
#' @return A list: `by_combination` (contributions of each predictor to every combination), `by_contrast` and `by_metacommunity` (signed contributions `E_*` and the observed `observed_*` change),
#'   `compensation` (levels `contrast` and `metacommunity`), `pairs` (for each pair of predictors, whether their net contributions oppose and the cancellation `K_pair`) and `diagnostics`
#'   (the exactness checks, rows flagged extreme because a fitted mean overflowed, and whether zero change lies inside the observed range of every change feature).
#' @seealso [st_change_model()], [st_response()]
#' @md
#' @export
st_contributions <- function(model) {
  stopifnot(inherits(model, "st_change_model")); if (!all(model$estimable)) stop("A component is not estimable; contributions need all four.")
  tr <- model$transitions; vars <- model$basis$vars; X <- model$X; Y <- model$Y; per <- tr$weight_group[model$valid]; nv <- length(vars)
  if (!nv) stop("The model has no environmental predictors.")
  traj <- .st_traj(X, model$B, vars, apply(Y, 2, max)); rc <- .st_rowcomp(traj$e)
  Hobs <- Y[, 1] + Y[, 3]; Fobs <- Y[, 2] + Y[, 4]; comps <- c("LH", "LD", "GH", "GD")
  chg <- grep(":d(P|S[123])$", colnames(X), value = TRUE)
  zero_ok <- vapply(vars, function(v) { cc <- grep(paste0("^", v, ":d(P|S[123])$"), chg, value = TRUE); if (!length(cc) || !isTRUE(model$time_varying[[v]])) NA else all(apply(X[, cc, drop = FALSE], 2, function(u) min(u) <= 0 && max(u) >= 0)) }, NA)
  long <- do.call(rbind, lapply(seq_len(nv), function(k) data.frame(combination = model$valid, period = per, predictor = vars[k], eLH = traj$e[, 1, k], eLD = traj$e[, 2, k], eGH = traj$e[, 3, k], eGD = traj$e[, 4, k],
    eH = rc$eH[, k], eF = rc$eF[, k], eN = rc$eN[, k], eA = rc$eA[, k], K_within = rc$Kw[, k], extreme = traj$extreme)))
  comb <- data.frame(combination = model$valid, period = per, observed_H = Hobs, observed_F = Fobs, G_env = rc$G, K_within = rc$Kw_sum, K_between = rc$Kb, K_total = rc$Kt, extreme = traj$extreme)
  m <- function(x) mean(x); prop <- function(num, den) if (is.finite(den) && den > 0) num / den else NA_real_
  reg <- do.call(rbind, lapply(sort(unique(per)), function(pp) { k <- long[long$period == pp, ]; o <- comb[comb$period == pp, ]
    do.call(rbind, lapply(vars, function(v) { s <- k[k$predictor == v, ]
      data.frame(period = pp, predictor = v, n_combinations = nrow(s), E_LH = m(s$eLH), E_LD = m(s$eLD), E_GH = m(s$eGH), E_GD = m(s$eGD), E_H = m(s$eH), E_F = m(s$eF), E_N = m(s$eN), E_A = m(s$eA),
                 observed_H = m(o$observed_H), observed_F = m(o$observed_F), observed_N = m(o$observed_F - o$observed_H), observed_A = m(o$observed_F + o$observed_H), share_extreme_rows = m(o$extreme)) })) }))
  rownames(reg) <- NULL
  regc <- function(R) { EH <- R$E_H; EF <- R$E_F; EN <- EF - EH; G <- sum(abs(EH) + abs(EF)); Kt <- G - abs(sum(EN)); Kw <- sum(abs(EH) + abs(EF) - abs(EN)); Kb <- sum(abs(EN)) - abs(sum(EN)); list(Kw = Kw, Kb = Kb, Kt = Kt, G = G, EN = sum(EN), identity = Kt - Kw - Kb) }
  cont <- do.call(rbind, lapply(sort(unique(per)), function(pp) { R <- reg[reg$period == pp, ]; q <- regc(R); o <- comb[comb$period == pp, ]; A_obs <- m(o$observed_F + o$observed_H)
    data.frame(level = "contrast", period = pp, n_combinations = nrow(o), K_within_predictors = q$Kw, K_between_predictors = q$Kb, K_total = q$Kt, G_env = q$G, net_env = q$EN, prop_within = prop(q$Kw, q$G), prop_between = prop(q$Kb, q$G), prop_total = prop(q$Kt, q$G),
      K_total_mean_within_combinations = m(o$K_total), G_env_mean_combinations = m(o$G_env), prop_total_mean_within_combinations = prop(m(o$K_total), m(o$G_env)), K_among_combinations = q$Kt - m(o$K_total),
      K_among_contrasts = NA_real_, observed_A = A_obs, observed_N = m(o$observed_F - o$observed_H), negligible = isTRUE(q$G < 0.05 * A_obs), identity_error = q$identity / max(1, q$G)) }))
  RS <- do.call(rbind, lapply(vars, function(v) { s <- reg[reg$predictor == v, ]; data.frame(predictor = v, E_LH = m(s$E_LH), E_LD = m(s$E_LD), E_GH = m(s$E_GH), E_GD = m(s$E_GD), E_H = m(s$E_H), E_F = m(s$E_F), E_N = m(s$E_N), E_A = m(s$E_A),
    observed_H = m(s$observed_H), observed_F = m(s$observed_F), observed_N = m(s$observed_N), observed_A = m(s$observed_A)) }))
  q <- regc(RS); A_obs <- RS$observed_A[1]
  stu <- data.frame(level = "metacommunity", period = NA_integer_, n_combinations = sum(cont$n_combinations), K_within_predictors = q$Kw, K_between_predictors = q$Kb, K_total = q$Kt, G_env = q$G, net_env = q$EN, prop_within = prop(q$Kw, q$G), prop_between = prop(q$Kb, q$G), prop_total = prop(q$Kt, q$G),
    K_total_mean_within_combinations = m(cont$K_total_mean_within_combinations), G_env_mean_combinations = m(cont$G_env_mean_combinations), prop_total_mean_within_combinations = prop(m(cont$K_total_mean_within_combinations), m(cont$G_env_mean_combinations)),
    K_among_combinations = m(cont$K_total) - m(cont$K_total_mean_within_combinations), K_among_contrasts = q$Kt - m(cont$K_total), observed_A = A_obs, observed_N = m(cont$observed_N), negligible = isTRUE(q$G < 0.05 * A_obs), identity_error = q$identity / max(1, q$G))
  pairs <- NULL
  if (nv > 1L) { pr <- t(utils::combn(vars, 2)); pairs <- do.call(rbind, lapply(seq_len(nrow(pr)), function(i) { a <- RS[RS$predictor == pr[i, 1], ]; b <- RS[RS$predictor == pr[i, 2], ]
    data.frame(predictor_1 = pr[i, 1], predictor_2 = pr[i, 2], E_N_1 = a$E_N, E_N_2 = b$E_N, E_H_1 = a$E_H, E_F_1 = a$E_F, E_H_2 = b$E_H, E_F_2 = b$E_F, opposing_net = a$E_N * b$E_N < 0,
               K_pair = abs(a$E_N) + abs(b$E_N) - abs(a$E_N + b$E_N), G_pair = abs(a$E_H) + abs(a$E_F) + abs(b$E_H) + abs(b$E_F), observed_A = A_obs) })); pairs$negligible <- pairs$G_pair < 0.05 * pairs$observed_A }
  diag <- data.frame(n_combinations = nrow(X), extreme_rows = sum(traj$extreme), extreme_share = mean(traj$extreme), identity_response = traj$identity_error,
                     identity_compensation = if (any(!traj$extreme)) max(rc$identity_rows[!traj$extreme], na.rm = TRUE) else NA_real_, identity_regional = max(abs(cont$identity_error), abs(stu$identity_error), na.rm = TRUE))
  structure(list(by_combination = long, by_contrast = reg, by_metacommunity = RS, compensation = rbind(cont, stu), pairs = pairs, diagnostics = diag,
                 zero_reference_supported = data.frame(predictor = vars, zero_inside_observed_range = unname(zero_ok)), combinations = comb), class = "st_contributions")
}

#' @rdname st_contributions
#' @param x An `st_contributions` object.
#' @param ... Unused.
#' @export
print.st_contributions <- function(x, ...) {
  cat("st_contributions: signed environmental contributions to the change (whole set of sites)\n"); print(format(x$by_metacommunity[, c("predictor", "E_H", "E_F", "E_N", "observed_N")], digits = 3), row.names = FALSE)
  k <- x$compensation[x$compensation$level == "metacommunity", ]
  cat(sprintf("Compensation: K_within = %.3g, K_between = %.3g, K_total = %.3g, G_env = %.3g (K_total/G_env = %s)%s\n", k$K_within_predictors, k$K_between_predictors, k$K_total, k$G_env,
    format(k$prop_total, digits = 3), if (isTRUE(k$negligible)) " [negligible relative to the observed change]" else ""))
  invisible(x)
}

# ---- internals ----
# Exact allocation of the change in each fitted part to the predictors' change features (E0: no environmental change; E1: observed).
.st_traj <- function(X, B, vars, Ymax) {
  chg <- grep(":d(P|S[123])$", colnames(X), value = TRUE); n <- nrow(X); nv <- length(vars)
  e <- array(NA_real_, c(n, 4, nv), dimnames = list(NULL, c("LH", "LD", "GH", "GD"), vars)); mu0 <- mu1 <- matrix(NA_real_, n, 4); dif <- matrix(NA_real_, n, 4)
  for (j in 1:4) { Bj <- B[[j]]; cols <- names(Bj$center); cs <- setNames(Bj$b[-1] / Bj$scale, cols)
    Z <- sweep(sweep(X[, cols, drop = FALSE], 2, Bj$center), 2, Bj$scale, "/"); eta1 <- Bj$b[1] + drop(Z %*% Bj$b[-1])
    dv <- vapply(vars, function(v) { cc <- intersect(cols, grep(paste0("^", v, ":d(P|S[123])$"), chg, value = TRUE)); if (!length(cc)) rep(0, n) else drop(X[, cc, drop = FALSE] %*% cs[cc]) }, numeric(n))
    if (!is.matrix(dv)) dv <- matrix(dv, ncol = nv)
    dt <- rowSums(dv); m0 <- exp(eta1 - dt); m1 <- exp(eta1); fac <- ifelse(abs(dt) < 1e-8, 1 + dt / 2, expm1(dt) / dt)
    for (k in seq_len(nv)) e[, j, k] <- dv[, k] * m0 * fac
    mu0[, j] <- m0; mu1[, j] <- m1; dif[, j] <- rowSums(e[, j, , drop = FALSE]) - (m1 - m0) }
  ext <- !is.finite(rowSums(mu0)) | !is.finite(rowSums(mu1)) | rowSums(sweep(mu0, 2, 2 * Ymax, ">")) > 0 | rowSums(sweep(mu1, 2, 2 * Ymax, ">")) > 0
  list(e = e, mu0 = mu0, mu1 = mu1, identity_error = if (any(!ext)) max(abs(dif[!ext, , drop = FALSE]), na.rm = TRUE) else NA_real_, extreme = ext)
}
# e: n x 4 x nv signed contributions of (LH, LD, GH, GD). Per-row contributions to H, F, N, A and the compensation quantities.
.st_rowcomp <- function(e) {
  nv <- dim(e)[3]; n <- dim(e)[1]; eH <- matrix(e[, 1, ] + e[, 3, ], n, nv); eF <- matrix(e[, 2, ] + e[, 4, ], n, nv); eN <- eF - eH; eA <- eF + eH
  Kw <- abs(eH) + abs(eF) - abs(eN); G <- rowSums(abs(eH) + abs(eF)); Kb <- rowSums(abs(eN)) - abs(rowSums(eN)); Kt <- G - abs(rowSums(eN))
  list(eH = eH, eF = eF, eN = eN, eA = eA, Kw = Kw, Kw_sum = rowSums(Kw), Kb = Kb, Kt = Kt, G = G, identity_rows = abs(Kt - rowSums(Kw) - Kb) / pmax(1, G))
}
