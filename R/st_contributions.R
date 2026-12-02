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
#' `K_total = sum K_within + K_between` (checked). They are reported per combination, per pair of dates (from the mean over combinations), per metacommunity (the equal-weight mean over its pairs of dates) and overall (the equal-weight mean over metacommunities),
#' as absolute amounts and as proportions of the gross environmental contribution `G_env = sum(|e_H| + |e_F|)`. The difference between levels separates cancellation among combinations, among pairs of dates and, with several
#' metacommunities, among metacommunities (`K_among_metacommunities`).
#' A case is `negligible` when `G_env` is under 5% of the observed gross change `A` of the same contrast.
#'
#' A combination is **extreme** when a fitted mean with or without the environmental change is non-finite or more than twice the largest observed value of that part (the no-change point is then far outside the data,
#' typically because an initial feature and its change are aliased, see `lambda` in [st_change_model()]). Extreme combinations are left out of all summaries (they stay in `by_combination` with `extreme = TRUE`); their share is reported (`share_extreme_rows`, `diagnostics`).
#'
#' Predictors that do not change through time have no change features and contribute exactly zero: they explain context (see [st_response()]), not change. These are fitted contributions along
#' a straight path in feature space, not causal effects and not predictive importance.
#'
#' @param model An `st_change_model`.
#' @return A list: `by_combination` (contributions of each predictor to every combination), `by_contrast`, `by_metacommunity` and, with several metacommunities, `by_overall` (signed contributions `E_*` and the observed `observed_*` change),
#'   `compensation` (levels `contrast`, `metacommunity` and `overall`), `pairs` (for each pair of predictors, whether their net contributions oppose and the cancellation `K_pair`) and `diagnostics`
#'   (the exactness checks, rows flagged extreme because a fitted mean overflowed, and whether zero change lies inside the observed range of every change feature).
#' @seealso [st_change_model()], [st_response()]
#' @md
#' @export
st_contributions <- function(model) {
  stopifnot(inherits(model, "st_change_model")); if (!all(model$estimable)) stop("A component is not estimable; contributions need all four.")
  tr <- model$transitions; vars <- model$basis$vars; X <- model$X; Y <- model$Y; per <- tr$weight_group[model$valid]; grp <- tr$rows$metacommunity[model$valid]; nv <- length(vars)
  if (!nv) stop("The model has no environmental predictors.")
  traj <- .st_traj(X, model$B, vars, apply(Y, 2, max)); rc <- .st_rowcomp(traj$e)
  Hobs <- Y[, 1] + Y[, 3]; Fobs <- Y[, 2] + Y[, 4]
  chg <- grep(":d(P|S[123])$", colnames(X), value = TRUE)
  zero_ok <- vapply(vars, function(v) { cc <- grep(paste0("^", v, ":d(P|S[123])$"), chg, value = TRUE); if (!length(cc) || !isTRUE(model$time_varying[[v]])) NA else all(apply(X[, cc, drop = FALSE], 2, function(u) min(u) <= 0 && max(u) >= 0)) }, NA)
  long <- do.call(rbind, lapply(seq_len(nv), function(k) data.frame(combination = model$valid, metacommunity = grp, period = per, predictor = vars[k], eLH = traj$e[, 1, k], eLD = traj$e[, 2, k], eGH = traj$e[, 3, k], eGD = traj$e[, 4, k],
    eH = rc$eH[, k], eF = rc$eF[, k], eN = rc$eN[, k], eA = rc$eA[, k], K_within = rc$Kw[, k], extreme = traj$extreme)))
  comb <- data.frame(combination = model$valid, metacommunity = grp, period = per, observed_H = Hobs, observed_F = Fobs, G_env = rc$G, K_within = rc$Kw_sum, K_between = rc$Kb, K_total = rc$Kt, extreme = traj$extreme)
  # summaries leave extreme combinations out (their share is reported); by_combination keeps every row with its `extreme` flag
  longm <- long; longm[longm$extreme, c("eLH", "eLD", "eGH", "eGD", "eH", "eF", "eN", "eA", "K_within")] <- NA_real_; combm <- comb; combm[combm$extreme, c("G_env", "K_within", "K_between", "K_total")] <- NA_real_
  m <- function(x) mean(x, na.rm = TRUE); prop <- function(num, den) if (is.finite(den) && den > 0) num / den else NA_real_
  regc <- function(R) { EH <- R$E_H; EF <- R$E_F; EN <- EF - EH; G <- sum(abs(EH) + abs(EF)); Kt <- G - abs(sum(EN)); Kw <- sum(abs(EH) + abs(EF) - abs(EN)); Kb <- sum(abs(EN)) - abs(sum(EN)); list(Kw = Kw, Kb = Kb, Kt = Kt, G = G, EN = sum(EN), identity = Kt - Kw - Kb) }
  crow <- function(level, g, pp, q, n, o_Kt, o_G, among_c, among_x, A_obs, N_obs) data.frame(level = level, metacommunity = g, period = pp, n_combinations = n, K_within_predictors = q$Kw, K_between_predictors = q$Kb, K_total = q$Kt, G_env = q$G, net_env = q$EN,
    prop_within = prop(q$Kw, q$G), prop_between = prop(q$Kb, q$G), prop_total = prop(q$Kt, q$G), K_total_mean_within_combinations = o_Kt, G_env_mean_combinations = o_G, prop_total_mean_within_combinations = prop(o_Kt, o_G),
    K_among_combinations = among_c, K_among_contrasts = among_x, K_among_metacommunities = NA_real_, observed_A = A_obs, observed_N = N_obs, negligible = isTRUE(q$G < 0.05 * A_obs), identity_error = q$identity / max(1, q$G))
  reg <- do.call(rbind, lapply(sort(unique(per)), function(pp) { k <- longm[longm$period == pp, ]; o <- combm[combm$period == pp, ]
    do.call(rbind, lapply(vars, function(v) { s <- k[k$predictor == v, ]
      data.frame(metacommunity = o$metacommunity[1], period = pp, predictor = v, n_combinations = nrow(s), E_LH = m(s$eLH), E_LD = m(s$eLD), E_GH = m(s$eGH), E_GD = m(s$eGD), E_H = m(s$eH), E_F = m(s$eF), E_N = m(s$eN), E_A = m(s$eA),
                 observed_H = m(o$observed_H), observed_F = m(o$observed_F), observed_N = m(o$observed_F - o$observed_H), observed_A = m(o$observed_F + o$observed_H), share_extreme_rows = m(o$extreme)) })) }))
  rownames(reg) <- NULL
  cont <- do.call(rbind, lapply(sort(unique(per)), function(pp) { R <- reg[reg$period == pp, ]; q <- regc(R); o <- combm[combm$period == pp, ]
    crow("contrast", o$metacommunity[1], pp, q, nrow(o), m(o$K_total), m(o$G_env), q$Kt - m(o$K_total), NA_real_, m(o$observed_F + o$observed_H), m(o$observed_F - o$observed_H)) }))
  means <- function(d, by) do.call(rbind, lapply(unique(d[[by]]), function(g) { s <- d[d[[by]] == g, ]; do.call(rbind, lapply(vars, function(v) { t <- s[s$predictor == v, ]
    data.frame(g, predictor = v, E_LH = m(t$E_LH), E_LD = m(t$E_LD), E_GH = m(t$E_GH), E_GD = m(t$E_GD), E_H = m(t$E_H), E_F = m(t$E_F), E_N = m(t$E_N), E_A = m(t$E_A), observed_H = m(t$observed_H), observed_F = m(t$observed_F), observed_N = m(t$observed_N), observed_A = m(t$observed_A)) })) }))
  RS <- means(reg, "metacommunity"); names(RS)[1] <- "metacommunity"; rownames(RS) <- NULL
  stu <- do.call(rbind, lapply(unique(RS$metacommunity), function(g) { R <- RS[RS$metacommunity == g, ]; q <- regc(R); cc <- cont[cont$metacommunity == g, ]
    crow("metacommunity", g, NA_integer_, q, sum(cc$n_combinations), m(cc$K_total_mean_within_combinations), m(cc$G_env_mean_combinations), m(cc$K_total) - m(cc$K_total_mean_within_combinations), q$Kt - m(cc$K_total), R$observed_A[1], m(cc$observed_N)) }))
  overall <- NULL; ROV <- NULL
  if (length(unique(RS$metacommunity)) > 1L) {
    ROV <- do.call(rbind, lapply(vars, function(v) { t <- RS[RS$predictor == v, ]; data.frame(predictor = v, E_LH = m(t$E_LH), E_LD = m(t$E_LD), E_GH = m(t$E_GH), E_GD = m(t$E_GD), E_H = m(t$E_H), E_F = m(t$E_F), E_N = m(t$E_N), E_A = m(t$E_A), observed_H = m(t$observed_H), observed_F = m(t$observed_F), observed_N = m(t$observed_N), observed_A = m(t$observed_A)) }))
    q <- regc(ROV); sm <- stu
    overall <- crow("overall", "overall", NA_integer_, q, sum(sm$n_combinations), m(sm$K_total_mean_within_combinations), m(sm$G_env_mean_combinations), m(sm$K_total) - m(sm$K_total_mean_within_combinations), m(sm$K_among_contrasts), ROV$observed_A[1], m(sm$observed_N))
    overall$K_among_metacommunities <- q$Kt - m(sm$K_total) }
  top <- if (is.null(ROV)) RS[, setdiff(names(RS), "metacommunity")] else ROV; A_top <- top$observed_A[1]
  pairs <- NULL
  if (nv > 1L) { pr <- t(utils::combn(vars, 2)); pairs <- do.call(rbind, lapply(seq_len(nrow(pr)), function(i) { a <- top[top$predictor == pr[i, 1], ]; b <- top[top$predictor == pr[i, 2], ]
    data.frame(predictor_1 = pr[i, 1], predictor_2 = pr[i, 2], E_N_1 = a$E_N, E_N_2 = b$E_N, E_H_1 = a$E_H, E_F_1 = a$E_F, E_H_2 = b$E_H, E_F_2 = b$E_F, opposing_net = a$E_N * b$E_N < 0,
               K_pair = abs(a$E_N) + abs(b$E_N) - abs(a$E_N + b$E_N), G_pair = abs(a$E_H) + abs(a$E_F) + abs(b$E_H) + abs(b$E_F), observed_A = A_top) })); pairs$negligible <- pairs$G_pair < 0.05 * pairs$observed_A }
  allc <- rbind(cont, stu, overall)
  diag <- data.frame(n_combinations = nrow(X), extreme_rows = sum(traj$extreme), extreme_share = mean(traj$extreme), identity_response = traj$identity_error,
                     identity_compensation = if (any(!traj$extreme)) max(rc$identity_rows[!traj$extreme], na.rm = TRUE) else NA_real_, identity_regional = max(abs(allc$identity_error), na.rm = TRUE))
  structure(list(by_combination = long, by_contrast = reg, by_metacommunity = RS, by_overall = ROV, compensation = allc, pairs = pairs, diagnostics = diag,
                 zero_reference_supported = data.frame(predictor = vars, zero_inside_observed_range = unname(zero_ok)), combinations = comb), class = "st_contributions")
}

#' @rdname st_contributions
#' @param x An `st_contributions` object.
#' @param ... Unused.
#' @export
print.st_contributions <- function(x, ...) {
  top <- if (is.null(x$by_overall)) x$by_metacommunity else x$by_overall; lev <- if (is.null(x$by_overall)) "metacommunity" else "overall"
  cat("st_contributions: signed environmental contributions to the change (", if (is.null(x$by_overall)) "whole set of sites" else paste0("overall, ", length(unique(x$by_metacommunity$metacommunity)), " metacommunities"), ")\n", sep = "")
  print(format(top[, c("predictor", "E_H", "E_F", "E_N", "observed_N")], digits = 3), row.names = FALSE)
  k <- x$compensation[x$compensation$level == lev, ][1, ]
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
