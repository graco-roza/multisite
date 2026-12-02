#' Environmental model of homogenisation and differentiation
#'
#' Step 2 of the change workflow. Explains the four parts of the change in dissimilarity (`LH`, `LD`, `GH`, `GD`, see [st_transitions()]) from the environment, with one
#' unpenalised log-link quasi-Poisson regression per part. Each part is a non-negative magnitude (the sign is a property of the part), so the model for part `j` is `mu_j = exp(eta_j)`
#' and the coefficients are signed. Derived quantities `H`, `F`, `N` and `A` (see [st_decompose()]) are built from the four fitted parts.
#'
#' For every predictor the model can use, for the sites in each combination,
#' * **initial position** (`position`): where the sites sit along the gradient at the first date (and its square, for curvature);
#' * **initial spread** (`spread`): how far apart the sites are along the gradient at the first date;
#' * **change in position** and **change in spread** (`change`): how much the position and the spread changed between the two dates.
#'
#' A predictor that does not change through time (for example land use measured once) has no change features: only its initial position and spread are used. Nothing is manufactured.
#'
#' These terms are always in the model, because they are what the environment is judged against: the initial dissimilarity, the initial mean richness, the elapsed time (when it varies) and,
#' when coordinates are supplied as a `lonlat` or `xy` space table, geographic distance and mean geographic position. Constant and exactly redundant columns are removed and reported.
#' By default no penalty is used, so models with few combinations or many correlated columns can be unstable or saturated: this is flagged in `diagnostics`, not hidden.
#' With few pairs of dates an initial feature and its change can be almost perfectly correlated; their coefficients are then not identified separately and can become very large with opposite effects
#' that cancel in the data but not in the counterfactual of [st_contributions()]. A ridge penalty on the environmental coefficients (`lambda`) keeps such pairs bounded; the nuisance terms are never penalised.
#'
#' @param formula One-sided. Predictors are the columns of the `predictors` table given to [st_transitions()]; `.` means all of them. By default each predictor uses all its features.
#'   `position(v)`, `spread(v)` and `change(v)` restrict a predictor to those features. Space terms are not allowed here: geography is a fixed nuisance term.
#' @param transitions An `st_transitions` object.
#' @param lambda Ridge penalty on the standardised environmental coefficients of the full model: `0` (default, unpenalised), a non-negative number, or `"gcv"` to choose it for each part
#'   by generalised cross-validation, an in-sample criterion computed from the fit (deviance and effective degrees of freedom; no data are held out), over `c(0, 10^seq(-6, 2, 0.5))`.
#'   The value used for each part is reported in `diagnostics` and `lambda`.
#' @return An object of class `st_change_model` with `coefficients` (every coefficient with the centring and scaling used, and the columns removed), `deviance`
#'   (`D2_full = 1 - Dev_full / Dev_null`, `D2_nuisance`, `D2_env = 1 - Dev_full / Dev_nuisance` and `dD2_env = D2_full - D2_nuisance`, per part), `derived` (in-sample R2 of `H`, `F`, `A` and `N`),
#'   `diagnostics` (convergence, rank, saturation, non-finite predictions), `splines` (scaling and spline knots of each predictor) and the fitted objects used by [st_response()] and [st_contributions()].
#'   Everything is in sample: there is no cross-validation.
#' @seealso [st_transitions()], [st_response()], [st_contributions()]
#' @md
#' @export
st_change_model <- function(formula = ~ ., transitions, lambda = 0) {
  tr <- transitions; stopifnot(inherits(tr, "st_transitions")); p <- tr$p
  if (any(grepl("space\\s*\\(", deparse(formula)))) stop("Space terms are not used in the change model: geographic distance and position are a fixed nuisance term when coordinates are supplied.")
  spec <- .st_spec(formula, p$env, character(), groups = c("position", "spread", "change"), allowed = c("position", "spread", "change"))
  if (length(spec$space)) stop("Space terms are not used in the change model: geographic distance and position are a fixed nuisance term when coordinates are supplied.")
  vars <- names(spec$use); basis <- .zst_basis(p, sort(unique(c(tr$a, tr$b))), vars)
  if (length(vars) && !length(basis$vars)) warning("No predictor has enough distinct values to be used: ", paste(basis$unsupported, collapse = ", "))
  d <- .st_change_design(tr, basis)
  valid <- which(!d$missing & stats::complete.cases(tr$phi) & is.finite(tr$endpoints[, "D1"]))
  if (length(valid) < 10L) stop("Only ", length(valid), " combinations have complete data; at least 10 are needed.")
  w <- .st_weights(tr$weight_group[valid], tr$rows$metacommunity[valid]); X <- d$x[valid, , drop = FALSE]; Y <- abs(tr$phi[valid, , drop = FALSE]); cc <- d$columns
  nuis <- cc$name[cc$group %in% c("nuisance", "geography")]
  env_ok <- vapply(seq_len(nrow(cc)), function(i) cc$predictor[i] != "" && cc$group[i] %in% spec$use[[cc$predictor[i]]], TRUE); envc <- cc$name[env_ok]
  pn <- .st_prep(X[, nuis, drop = FALSE], w); pf <- .st_prep(X[, c(nuis, envc), drop = FALSE], w); n <- length(valid)
  null_Z <- matrix(1, n, 1, dimnames = list(NULL, "intercept")); comps <- c("LH", "LD", "GH", "GD")
  if (!(identical(lambda, "gcv") || (is.numeric(lambda) && length(lambda) == 1L && is.finite(lambda) && lambda >= 0))) stop("`lambda` must be a non-negative number or \"gcv\".")
  pen <- colnames(pf$Z) %in% envc
  full_fit <- function(y) if (identical(lambda, "gcv")) .st_fit_gcv(pf$Z, y, w, pen) else .st_fit1(pf$Z, y, w, pen, lambda)
  fits <- lapply(1:4, function(j) list(null = .st_fit1(null_Z, Y[, j], w), nuisance = .st_fit1(pn$Z, Y[, j], w), full = full_fit(Y[, j])))
  names(fits) <- comps
  ok <- vapply(fits, function(f) !is.null(f$full$b) && !is.null(f$null$b), TRUE)
  if (!all(ok)) warning("Not estimable: ", paste(comps[!ok], collapse = ", "), " is zero in every combination.")
  coefs <- do.call(rbind, lapply(comps[ok], function(cp) { f <- fits[[cp]]
    one <- function(fit, pr, nm) data.frame(component = cp, model = nm, term = c("(Intercept)", pr$cols), coefficient = fit$b, center = c(NA_real_, unname(pr$center)), scale = c(NA_real_, unname(pr$scale)), status = "estimated")
    rem <- function(pr, nm) { t <- c(pr$constant, pr$redundant); if (!length(t)) NULL else data.frame(component = cp, model = nm, term = t, coefficient = NA_real_, center = NA_real_, scale = NA_real_, status = c(rep("removed: constant", length(pr$constant)), rep("removed: exactly redundant", length(pr$redundant)))) }
    rbind(one(f$full, pf, "full"), one(f$nuisance, pn, "nuisance"), rem(pf, "full"), rem(pn, "nuisance")) })); rownames(coefs) <- NULL
  dev <- do.call(rbind, lapply(comps[ok], function(cp) { f <- fits[[cp]]; j <- match(cp, comps); d0 <- .st_dev(Y[, j], f$null$mu, w); dn <- .st_dev(Y[, j], f$nuisance$mu, w); df <- .st_dev(Y[, j], f$full$mu, w)
    data.frame(component = cp, dev_null = d0, dev_nuisance = dn, dev_full = df, D2_full = 1 - df / d0, D2_nuisance = 1 - dn / d0, D2_env = 1 - df / dn, dD2_env = (1 - df / d0) - (1 - dn / d0)) }))
  derived <- NULL
  if (all(ok)) { r2 <- function(obs, pred) 1 - sum(w * (obs - pred)^2) / sum(w * (obs - sum(w * obs))^2)
    Tt <- .st_derived(Y); Fm <- .st_derived(sapply(comps, function(cp) fits[[cp]]$full$mu)); Nm <- .st_derived(sapply(comps, function(cp) fits[[cp]]$nuisance$mu))
    derived <- do.call(rbind, lapply(c("H", "F", "A", "N"), function(k) data.frame(response = k, R2_full = r2(Tt[, k], Fm[, k]), R2_nuisance = r2(Tt[, k], Nm[, k]), dR2_env = r2(Tt[, k], Fm[, k]) - r2(Tt[, k], Nm[, k])))) }
  diag <- do.call(rbind, lapply(comps[ok], function(cp) { j <- match(cp, comps); f <- fits[[cp]]
    mk <- function(fit, pr, nm) data.frame(component = cp, model = nm, n_rows = n, n_contrasts = length(unique(tr$weight_group[valid])), n_columns_fitted = if (is.null(pr)) 0L else length(pr$cols), rank = if (is.null(pr)) 1L else pr$rank,
      dropped_constant = if (is.null(pr)) "" else paste(pr$constant, collapse = ";"), dropped_redundant = if (is.null(pr)) "" else paste(pr$redundant, collapse = ";"), converged = fit$converged, max_score = fit$score,
      nonfinite_predictions = sum(!is.finite(fit$mu)), max_prediction_ratio = max(fit$mu) / max(Y[, j]), lambda = if (is.null(fit$lambda)) 0 else fit$lambda, edf = if (is.null(fit$edf)) NA_real_ else fit$edf, saturated = (if (is.null(pr)) 1L else pr$rank) >= n - 1L, low_df = n < 5 * (if (is.null(pr)) 1L else pr$rank))
    rbind(mk(f$null, NULL, "null"), mk(f$nuisance, pn, "nuisance"), mk(f$full, pf, "full")) }))
  sp <- do.call(rbind, lapply(basis$vars, function(v) { s <- basis$native$splines[[match(v, basis$vars)]]; kn <- attr(s, "knots"); bk <- attr(s, "Boundary.knots")
    data.frame(variable = v, parameter = c("env_center", "env_scale", "boundary_knot_low", "boundary_knot_high", if (length(kn)) paste0("knot_", seq_along(kn))), value = c(basis$native$center[[v]], basis$native$scale[[v]], bk, as.numeric(kn))) }))
  chg <- grep(":d(P|S[123])$", colnames(X), value = TRUE)
  time_varying <- vapply(basis$vars, function(v) any(abs(X[, intersect(chg, grep(paste0("^", v, ":"), chg, value = TRUE)), drop = FALSE]) > 1e-12), TRUE)
  structure(list(formula = formula, spec = spec, transitions = tr, basis = basis, design = d, valid = valid, weights = w, X = X, Y = Y, columns = cc, nuisance = nuis, env_columns = envc,
                 prep = list(nuisance = pn, full = pf), fits = fits, estimable = ok, coefficients = coefs, deviance = dev, derived = derived, diagnostics = diag, splines = sp, time_varying = time_varying,
                 B = .st_betas(fits, pf), lambda = vapply(fits, function(f) if (is.null(f$full$lambda)) 0 else f$full$lambda, 0)), class = "st_change_model")
}

#' @rdname st_change_model
#' @param x An `st_change_model` object.
#' @param ... Unused.
#' @export
print.st_change_model <- function(x, ...) {
  cat("st_change_model:", deparse(x$formula), "|", nrow(x$X), "combinations,", length(unique(x$transitions$weight_group[x$valid])), "contrasts\nDeviance explained (in sample):\n")
  print(format(x$deviance[, c("component", "D2_full", "D2_nuisance", "D2_env")], digits = 3), row.names = FALSE)
  if (!is.null(x$derived)) { cat("R2 of derived responses (in sample):\n"); print(format(x$derived, digits = 3), row.names = FALSE) }
  dg <- x$diagnostics; bad <- dg[dg$model == "full" & (is.na(dg$converged) | !dg$converged | dg$saturated | dg$low_df | dg$nonfinite_predictions > 0), ]
  if (nrow(bad)) cat("Flags:", paste0(bad$component, " (", trimws(paste0(ifelse(!bad$converged, "not converged ", ""), ifelse(bad$saturated, "saturated ", ""), ifelse(bad$low_df, "few combinations per column", ""))), ")"), "\n")
  invisible(x)
}

# ---- internals ----
# Equal total weight for every metacommunity, within it for every contrast (pair of dates), and within a contrast for every combination.
.st_weights <- function(group, meta = NULL) {
  if (is.null(meta)) meta <- rep("all", length(group))
  n_comb <- stats::ave(rep(1, length(group)), group, FUN = sum); n_per <- tapply(group, meta, function(g) length(unique(g)))[as.character(meta)]
  w <- 1 / n_comb / as.vector(n_per) / length(unique(meta)); w / sum(w)
}
.st_dev <- function(y, mu, w) { mu <- pmax(mu, 1e-300); 2 * sum(w * (ifelse(y > 0, y * log(y / mu), 0) - (y - mu))) }
# Standardise with the weighted rule, drop constant columns, then exactly redundant columns (QR).
.st_prep <- function(X, w) {
  pr <- .zst_prepare(X, w); Z <- pr$X; red <- character()
  if (ncol(Z) > 1L) { qq <- qr(Z, tol = 1e-9); if (qq$rank < ncol(Z)) { ok <- sort(qq$pivot[seq_len(qq$rank)]); red <- setdiff(colnames(Z)[-ok], "intercept"); Z <- Z[, ok, drop = FALSE] } }
  cols <- setdiff(colnames(Z), "intercept")
  list(Z = Z, cols = cols, center = pr$center[cols], scale = pr$scale[cols], constant = pr$constant, redundant = red, rank = qr(Z)$rank)
}
# Log-link quasi-Poisson fit by damped Newton steps, with an optional ridge penalty lambda / 2 * sum(b[pen]^2) on the standardised columns flagged in `pen`;
# the magnitude is scaled by its weighted mean so the intercept absorbs the scale. Returns the coefficients and the effective degrees of freedom.
.zst_pois <- function(X, y, w, pen = rep(FALSE, ncol(X)), lambda = 0) {
  m <- sum(w * y); if (m < 1e-12) return(NULL)
  y <- y / m; P <- diag(lambda * as.numeric(pen), ncol(X)); val <- function(b) { e <- drop(X %*% b); sum(w * (exp(e) - y * e)) + 0.5 * sum(b * drop(P %*% b)) }
  b <- rep(0, ncol(X))
  for (i in 1:60) { mu <- exp(drop(X %*% b)); g <- crossprod(X, w * (y - mu)) - drop(P %*% b); s <- drop(solve(crossprod(X, X * (w * mu)) + P + diag(1e-10, ncol(X)), g)); f <- val(b); h <- 1
    while (h > 1e-6 && !(val(b + h * s) <= f + 1e-12)) h <- h / 2
    b <- b + h * s; if (max(abs(h * s)) < 1e-8) break }
  mu <- exp(drop(X %*% b)); XtWX <- crossprod(X, X * (w * mu)); edf <- sum(diag(solve(XtWX + P + diag(1e-10, ncol(X)), XtWX)))
  list(b = c(b[1] + log(m), b[-1]), edf = edf, dev_scaled = .st_dev(y, mu, w))
}
.st_fit1 <- function(Z, y, w, pen = rep(FALSE, ncol(Z)), lambda = 0) {
  r <- .zst_pois(Z, y, w, pen, lambda); if (is.null(r)) return(list(b = NULL, mu = rep(0, length(y)), converged = NA, score = NA_real_, lambda = lambda, edf = NA_real_))
  b <- r$b; mu <- exp(drop(Z %*% b)); g <- drop(crossprod(Z, w * (y - mu)) - lambda * pen * c(0, b[-1])) / max(sum(w * y), 1e-12)
  list(b = b, mu = mu, converged = all(is.finite(b)) && max(abs(g)) < 1e-6, score = max(abs(g)), lambda = lambda, edf = r$edf, dev_scaled = r$dev_scaled)
}
# Ridge penalty chosen by generalised cross-validation, GCV = deviance / (1 - edf / n)^2 (in sample; nothing is held out).
.st_fit_gcv <- function(Z, y, w, pen, grid = c(0, 10^seq(-6, 2, 0.5))) {
  n <- length(y); fs <- lapply(grid, function(l) .st_fit1(Z, y, w, pen, l)); if (is.null(fs[[1]]$b)) return(fs[[1]])
  gcv <- vapply(fs, function(f) if (is.null(f$b) || !is.finite(f$edf) || f$edf >= n) Inf else f$dev_scaled / (1 - f$edf / n)^2, 0); k <- which.min(gcv); out <- fs[[k]]; out$gcv <- gcv[k]; out
}
# M: magnitudes (LH, LD, GH, GD, all >= 0). Returns the signed parts and H, F, N, A.
.st_derived <- function(M) { M <- as.matrix(M); cbind(LH = -M[, 1], LD = M[, 2], GH = -M[, 3], GD = M[, 4], H = M[, 1] + M[, 3], F = M[, 2] + M[, 4], N = (M[, 2] + M[, 4]) - (M[, 1] + M[, 3]), A = (M[, 2] + M[, 4]) + (M[, 1] + M[, 3])) }
.st_betas <- function(fits, pf) lapply(fits, function(f) if (is.null(f$full$b)) NULL else list(b = f$full$b, center = pf$center, scale = pf$scale))

# Coordinates for the geography nuisance: the first lonlat or xy space table.
.st_geo <- function(tr) {
  t <- Filter(function(t) t$type %in% c("lonlat", "xy"), tr$space); if (!length(t)) return(NULL)
  t <- t[[1]]; list(xy = t$x, geo = if (t$type == "lonlat") "haversine" else "euclidean", names = if (t$type == "lonlat") c("latitude", "longitude") else c("position_x", "position_y"))
}
# Design of the change model: initial features, changes in the features between the two dates, and the fixed nuisance terms.
.st_change_design <- function(tr, basis) {
  p <- tr$p; a <- tr$a; b <- tr$b; geo <- .st_geo(tr); n <- nrow(a)
  d0 <- .zst_design(p, a, basis, coords = geo$xy, geo = if (is.null(geo)) "euclidean" else geo$geo, curvature = TRUE)
  keep <- d0$columns$predictor != "" | d0$columns$name == "space"; X <- d0$x[, keep, drop = FALSE]; cc <- d0$columns[keep, , drop = FALSE]
  cc$group[cc$name == "space"] <- "geography"; cc$group[grepl(":S[123]$", cc$name)] <- "spread"; cc$group[grepl(":(P|Q)$", cc$name)] <- "position"
  missing <- d0$missing; extra <- NULL
  if (length(basis$vars)) {
    f <- .zst_design(p, b, basis); col <- grep(":(P|S[123])$", colnames(f$x), value = TRUE)
    D <- f$x[, col, drop = FALSE] - X[, col, drop = FALSE]; colnames(D) <- sub(":", ":d", col)
    X <- cbind(X, D); cc <- rbind(cc, data.frame(name = colnames(D), predictor = sub(":.*$", "", colnames(D)), group = "change")); missing <- missing | f$missing
  }
  add <- function(m, nm, pred = "", group = "nuisance") { m <- matrix(m, ncol = length(nm), dimnames = list(NULL, nm)); X <<- cbind(X, m); cc <<- rbind(cc, data.frame(name = nm, predictor = pred, group = group)) }
  add(cbind(tr$endpoints[, "D0"], log1p(tr$rows$lag), log1p(rowMeans(matrix(rowSums(p$x)[a], n)))), c("initial_dissimilarity", "log_lag", "initial_mean_richness"))
  if (!is.null(geo)) { xy <- geo$xy[match(p$records$site, rownames(geo$xy)), , drop = FALSE]; add(vapply(1:2, function(j) rowMeans(matrix(xy[a, j], n)), numeric(n)), geo$names, group = "geography") }
  rownames(cc) <- NULL; list(x = X, columns = cc, missing = missing | rowSums(!is.finite(X)) > 0)
}
