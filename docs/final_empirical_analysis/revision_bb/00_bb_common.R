# 00_bb_common.R: GDUM-style inference pipeline (Hernandez-Carrasco et al. 2026, Ecology Letters, Sec. 2.3 option 2) ported to the principal additive MS-GDUM.
# Full-data fit; uncertainty by Bayesian bootstrapping over SITES: d ~ Dirichlet(1,...,1), w_i = n d_i, and each site combination is weighted by the PRODUCT of the weights of its k sites (k = 2 reduces to the paper's w_i w_j).
# Outputs per cell (taxon x order): I-spline spread transformations f(x) with bands, explicit position contributions g(x), coefficients with 95%/50% intervals, and within-order Shapley/Owen attribution on the full data.
# No new estimator: same additive model, same coherent/independent architectures, same ridge, same 6,000 training combinations (seed 7000 + k) as revision_fig6.
source("revision_fig6/00_fig6_common.R")
PRED3 <- c("TP", "TN", "Chla"); NGRID <- 60L
bb_setup <- function(tx, k, pool = "shared") {
  d <- get_d(pool, tx); n <- nrow(d$env)
  E <- data.frame(TP = log10(d$env$TP), TN = log10(d$env$TN), Chla = log10(d$env$Chla)); xy <- as.matrix(d$env[, c("lon", "lat")])
  idx <- sample_sets(n, k, 6000, seed = 7000 + k)
  dd <- ugdm_component_design(E, idx, "additive", coordinates = xy, lonlat = TRUE); y <- ugdm_component_response(d$x, dd$idx)
  cn <- colnames(layoutfn(dd, TRUE)$X); grids <- list(); Bz <- list(); Xg <- list()
  for (v in PRED3) {
    dom <- quantile(E[[v]], c(.02, .98), names = FALSE); zg <- seq(dom[1], dom[2], length.out = NGRID)
    ctr <- dd$basis$center[[v]]; scl <- dd$basis$scale[[v]]; spl <- dd$basis$splines[[match(v, dd$vars)]]; bnd <- attr(spl, "Boundary.knots")
    Bz[[v]] <- unclass(predict(spl, pmin(pmax((zg - ctr) / scl, bnd[1]), bnd[2])))[, 1:3, drop = FALSE]
    Eg <- data.frame(TP = median(E$TP), TN = median(E$TN), Chla = median(E$Chla))[rep(1, NGRID * k), ]; Eg[[v]] <- rep(zg, each = k)
    ig <- matrix(seq_len(nrow(Eg)), ncol = k, byrow = TRUE); xyg <- matrix(rep(colMeans(xy), nrow(Eg)), ncol = 2, byrow = TRUE)
    zz <- ugdm_component_design(Eg, ig, "additive", coordinates = xyg, lonlat = TRUE, reference = dd); Xg[[v]] <- layoutfn(zz, TRUE)$X; stopifnot(identical(colnames(Xg[[v]]), cn))
    grids[[v]] <- zg }
  list(tx = tx, k = k, pool = pool, n = n, E = E, xy = xy, dd = dd, y = y, cn = cn, grids = grids, Bz = Bz, Xg = Xg) }
bb_extract <- function(S, fc, fi, im, im2, rep, ess) {
  cf <- list(); cu <- list()
  for (st in names(fi$fits)) { b <- setNames(drop(fi$transform %*% fi$fits[[st]]$coef), S$cn)
    cf[[length(cf) + 1]] <- data.frame(rep = rep, architecture = "independent", stage = st, term = S$cn, value = unname(b))
    for (v in PRED3) { sp <- b[paste0(v, "_f", 1:3)]; fz <- drop(S$Bz[[v]] %*% sp); ps <- b[c(v, paste0(v, "_quadratic"), paste0(v, "_cubic"))]; gz <- drop(S$Xg[[v]][, names(ps), drop = FALSE] %*% ps)
      cu[[length(cu) + 1]] <- data.frame(rep = rep, stage = st, predictor = v, x_log10 = S$grids[[v]], f_spread = fz - fz[1], g_position = gz - gz[1]) } }
  for (st in names(fc$fits)) { b <- setNames(drop(fc$transform %*% fc$fits[[st]]$coef), S$cn); cf[[length(cf) + 1]] <- data.frame(rep = rep, architecture = "coherent", stage = st, term = S$cn, value = unname(b)) }
  h <- im$hierarchy; h2 <- im2$hierarchy; list(coef = do.call(rbind, cf), curve = do.call(rbind, cu),
    imp = data.frame(rep = rep, response = h$response, predictor = h$predictor, term = if (is.null(h$term)) "predictor" else h$term, absolute = h$absolute, relative = h$relative, D2 = h$D2),
    imp_pred = data.frame(rep = rep, response = h2$response, predictor = h2$predictor, absolute = h2$absolute, relative = h2$relative, D2 = h2$D2),
    diag = data.frame(rep = rep, ess_combinations = ess, converged_coherent = isTRUE(fc$converged), converged_independent = isTRUE(fi$converged), n_failed_coalitions = length(im$diagnostics$failed_coalitions), n_failed_coalitions_predictor = length(im2$diagnostics$failed_coalitions))) }
bb_rep <- function(S, rep, seed) {
  if (rep == 0L) { sw <- NULL; ess <- nrow(S$dd$idx) } else { set.seed(seed); e <- rexp(S$n); ws <- S$n * e / sum(e); sw <- apply(S$dd$idx, 1, function(i) prod(ws[i])); ess <- sum(sw)^2 / sum(sw^2) }
  tryCatch({ fc <- ugdm_fit_components(S$dd, S$y, "coherent", sampling_weights = sw); fi <- ugdm_fit_components(S$dd, S$y, "independent", sampling_weights = sw)
    im <- ugdm_component_importance(fc, S$dd, S$y, resolution = "hierarchy", exact_max = 8L, seed = 1L); im2 <- ugdm_component_importance(fc, S$dd, S$y, resolution = "predictor", exact_max = 8L, seed = 1L); bb_extract(S, fc, fi, im, im2, rep, ess) }, error = function(e) list(error = data.frame(rep = rep, message = conditionMessage(e)))) }
