# 00_rank_common.R: predictor-ranking recovery validation for the within-order Shapley/Owen attribution (principal additive package, NO interactions).
# Run from final/ with ZG_LIB6 = library built from principal/additive-msgdum.
# Estimand: ugdm_component_importance (coherent component models: total, occupancy-associated, heterogeneity; Shapley across predictor groups, Owen within predictor between spread and position)
#           and ugdm_within_order_importance (single-response position models: incidence "total" and "relative" abundance). Held-out deviance gains evaluated on independent test sites.
# Reference importance = the SAME estimand evaluated on a large independent population (see ref_*), never raw generating coefficients.
.libPaths(c(Sys.getenv("ZG_LIB6"), .libPaths())); suppressMessages({library(zetaGDUM); library(dplyr); library(parallel)})
PREDS <- paste0("X", 1:5); RELEVANT <- c("X1", "X2", "X3"); IRRELEVANT <- c("X4", "X5", "distance")
PEN <- list(spread_smooth = .002, position_smooth = .002, ridge = 1e-4)   # as Figure 5 matched-penalty fits
TIE <- 0.05                                                              # pre-declared: reference shares closer than this are "approximately equal"
# ---------- environment: Gaussian copula with uniform marginals; X1-X4 mutually correlated (latent rho), X5 independent; coordinates random (distance has no true effect)
gen_env5 <- function(n, rho) {
  S <- diag(5); S[1:4, 1:4] <- rho; diag(S) <- 1; Z <- matrix(rnorm(n * 5), n, 5) %*% chol(S)
  E <- as.data.frame(pnorm(Z)); names(E) <- PREDS
  list(E = E, xy = cbind(lon = runif(n, -100, -80), lat = runif(n, 30, 45))) }
rand_sets <- function(sites, k, C) { m <- t(vapply(seq_len(C), function(i) sample.int(length(sites), k), integer(k))); matrix(sites[m], C, k) }
hav <- function(xy) { r <- pi / 180; lo <- xy[, 1] * r; la <- xy[, 2] * r; dl <- outer(lo, lo, "-"); dp <- outer(la, la, "-"); a <- sin(dp / 2)^2 + outer(cos(la), cos(la)) * sin(dl / 2)^2; D <- 6371 * 2 * asin(sqrt(pmin(1, a))); dim(D) <- dim(a); D }
# ---------- known-parameter truth on the package's own layout columns
beta_vec <- function(nm, aS, bP, int = 0) { b <- setNames(numeric(length(nm)), nm); b[1] <- int
  for (j in seq_along(PREDS)) { p <- PREDS[j]; b[paste0(p, "_f", 1:3)] <- aS[j] * c(1, .7, .4); b[c(p, paste0(p, "_quadratic"), paste0(p, "_cubic"))] <- bP[j] * c(1, -.25, .1) }; b }
set_int <- function(b, X, target) { oth <- drop(X[, -1, drop = FALSE] %*% b[-1]); b[1] <- uniroot(function(a) mean(plogis(a + oth)) - target, c(-15, 15))$root; b }
mk_resp <- function(Y, sets) structure(Y, sets = sets, class = c("ugdm_component_response", "matrix", "array"))
# ---------- site-level metacommunity (5 predictors): X1 compositional turnover (specialist niches along X1), X2 dominance (generalist share rises with X2), X3 mixed (niches along X3 and a weak dominance effect), X4/X5 no effect
set.seed(4243); NT <- 200L; GU <- rep(c("s1", "s3", "g"), c(90, 60, 50)); OPT <- c(seq(-.05, 1.05, length.out = 90), seq(-.05, 1.05, length.out = 60), rep(.5, 50)); SDN <- c(rep(.10, 90), rep(.12, 60), rep(.5, 50)); AB <- exp(rnorm(NT, 0, .5))
META <- list(s2 = 10, s3 = 3, m1 = 1, m3 = .8)   # dominance slopes (X2, X3) and guild multipliers
meta_P <- function(E, par = META) { u1 <- E$X1; u2 <- E$X2; u3 <- E$X3
  pg <- .1 + .8 * plogis(par$s2 * (u2 - .5) + par$s3 * (u3 - .5)); W <- matrix(0, nrow(E), NT)
  for (i in which(GU == "s1")) W[, i] <- par$m1 * AB[i] * exp(-.5 * ((u1 - OPT[i]) / SDN[i])^2) * (1 - pg)
  for (i in which(GU == "s3")) W[, i] <- par$m3 * AB[i] * exp(-.5 * ((u3 - OPT[i]) / SDN[i])^2) * (1 - pg)
  for (i in which(GU == "g")) W[, i] <- AB[i] * exp(-.5 * ((u1 - .5) / .5)^2) * pg * exp(-.5 * ((u3 - .5) / .5)^2)
  W / rowSums(W) }
meta_counts <- function(E, par = META, N = 2000L) { P <- meta_P(E, par); cnt <- t(vapply(seq_len(nrow(P)), function(i) rmultinom(1, N, P[i, ])[, 1], numeric(NT))); colnames(cnt) <- sprintf("sp%03d", seq_len(NT)); cnt }
# ---------- designs and fits
comp_design <- function(E, xy, sets, ref = NULL) ugdm_component_design(E, sets, "additive", coordinates = xy, lonlat = TRUE, reference = ref)
pos_design <- function(E, xy, sets, ref = NULL) { storage.mode(sets) <- "double"; d0 <- if (is.null(ref)) ugdm_design(E, sets, dist_matrix = hav(xy)) else ugdm_design(E, sets, dist_matrix = hav(xy), ref = ref$base); list(base = d0, int = ugdm_position_design(d0, E, "nonlinear")) }
# ---------- importance (estimated): fit on training sets, attribute on independent test sites
imp_component <- function(dtr, ytr, dte, yte, seed, resolution = "hierarchy") { f <- ugdm_fit_components(dtr, ytr, "coherent"); im <- ugdm_component_importance(f, dtr, ytr, evaluation = dte, evaluation_response = yte, resolution = resolution, exact_max = 8L, seed = seed)
  h <- im$hierarchy; data.frame(framework = "component", response = h$response, predictor = h$predictor, term = if (is.null(h$term)) "predictor" else h$term, absolute = h$absolute, relative = h$relative, D2 = h$D2, converged = isTRUE(f$converged), n_failed = length(im$diagnostics$failed_coalitions)) }
imp_position <- function(dtr, y, tr, dte, yte, trte, resp, seed) { k <- y >= 0; f <- ugdm_fit_position(dtr$int, y, tr, spread_smooth = PEN$spread_smooth, position_smooth = PEN$position_smooth, ridge = PEN$ridge)
  im <- ugdm_within_order_importance(f, dtr$int, y, tr, evaluation = dte$int, evaluation_y = yte, evaluation_trials = trte, seed = seed, failure = "warn"); h <- im$hierarchy; D2 <- im$predictors$total
  data.frame(framework = "position", response = resp, predictor = h$predictor, term = h$component, absolute = h$absolute, relative = h$relative, D2 = D2, converged = isTRUE(f$converged), n_failed = length(im$diagnostics$failures)) }
