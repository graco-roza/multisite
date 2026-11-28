source("docs/experimental/spatiotemporal/phase6_joint_model/scripts/common.R")
tests <- list()
verify <- function(label, condition) { tests[[label]] <<- isTRUE(condition); if (!isTRUE(condition)) message("FAILED: ", label) }
near <- function(a, b, tol = 1e-10) identical(dim(a), dim(b)) && all(is.na(a) == is.na(b)) && max(0, abs(a - b), na.rm = TRUE) < tol
vec <- function(a, b, tol = 1e-10) near(as.numeric(a), as.numeric(b), tol)

sim <- st5_simulate(5, 9, 35, 8, "irregular")
rec <- st5_missing(sim, .25, "random", 33)
p <- st5_input(rec, abundance = sim$abundance, env = sim$env)
pb <- st5_input(rec, incidence = sim$abundance > 0, env = sim$env)
coords <- sim$xy; rownames(coords) <- as.character(seq_len(nrow(coords)))
N <- nrow(p$x)
all2 <- st6_combinations(p, 2, exhaustive = TRUE)
cfg <- st6_configuration(p, all2$idx, coords)
s <- p$records$site; t <- p$records$time; a <- all2$idx[, 1]; b <- all2$idx[, 2]
verify("every distinct pair of observed communities is enumerated once",
       nrow(all2$idx) == choose(N, 2) && !anyDuplicated(all2$idx) && all(a < b))
verify("pair class matches site and time identity", all(all2$class == ifelse(t[a] == t[b], "spatial", ifelse(s[a] == s[b], "temporal", "mixed"))))
verify("pair classes recomputed from keys agree", all(cfg$class == all2$class))
verify("pair class indicators sum to one", near(rowSums(cfg[, c("pi_spatial", "pi_temporal", "pi_mixed")]), rep(1, nrow(cfg))) &&
       all(as.matrix(cfg[, c("pi_spatial", "pi_temporal", "pi_mixed")]) %in% 0:1))
verify("closed-form counts equal enumeration at orders two to four", all(vapply(2:4, function(q) {
  e <- if (q == 2) all2 else st6_combinations(p, q, exhaustive = TRUE, obs = 1:22)
  all(st6_counts(p, q, if (q == 2) seq_len(N) else 1:22) == table(e$class))
}, TRUE)))
verify("actual lag and geographic distance", vec(cfg$L, abs(t[a] - t[b])) && vec(cfg$G, sqrt(rowSums((coords[s[a], ] - coords[s[b], ])^2))))
verify("unavailable site-times are absent observations, not empty communities", N == sum(rec$available) && sum(!is.na(p$index)) == N)
verify("every observed community is eligible", setequal(unique(as.vector(all2$idx)), seq_len(N)))

D <- st6_dissimilarity(p, all2$idx, TRUE)
X <- p$x + 0; Q <- p$a / rowSums(p$a)
bi <- betapart::beta.pair(X, "sorensen")
pick <- function(d) as.matrix(d)[all2$idx]
verify("pairwise incidence equals Sorensen", vec(D[, "incidence"], pick(bi$beta.sor)))
verify("pairwise turnover equals Simpson", vec(D[, "turnover"], pick(bi$beta.sim)))
verify("pairwise nestedness equals the Baselga component", vec(D[, "nestedness"], pick(bi$beta.sne)))
bc <- vapply(seq_len(nrow(all2$idx)), function(i) sum(abs(Q[a[i], ] - Q[b[i], ])) / 2, 0)
verify("pairwise abundance equals relative Bray-Curtis", vec(D[, "abundance"], bc))
for (q in c(2L, 3L, 4L, 6L)) {
  cc <- st6_combinations(p, q, 60L, seed = q)
  d <- st6_dissimilarity(p, cc$idx, TRUE)
  cf <- st6_configuration(p, cc$idx, coords)
  brute <- t(apply(cc$idx, 1, function(i) {
    x <- X[i, ]; r <- rowSums(x); z <- sum(apply(x, 2, prod)); w <- st3_abundance_partition(p$a[i, ])$diversity
    c(1 - z / mean(r), 1 - z / min(r), 1 - sum(apply(Q[i, ], 2, min)), w[c("occupancy", "numerical")])
  }))
  verify(paste("definitions at order", q), near(unname(d[, c("incidence", "turnover", "abundance", "occupancy", "numerical")]), unname(brute)))
  verify(paste("additive partitions at order", q), vec(d[, "incidence"], d[, "turnover"] + d[, "nestedness"]) &&
         vec(d[, "abundance"], d[, "occupancy"] + d[, "numerical"]) && all(d[, st6_metrics] >= 0 & d[, st6_metrics] <= 1, na.rm = TRUE))
  perm <- cc$idx[, sample.int(q)]
  bs <- st6_basis(p, seq_len(N))
  verify(paste("permutation invariance at order", q), near(d, st6_dissimilarity(p, perm, TRUE)) &&
         near(st6_design(p, cc$idx, bs, coords = coords)$x, st6_design(p, perm, bs, coords = coords)$x))
  verify(paste("class by distinct sites and times at order", q), all(
    cf$k == apply(cc$idx, 1, function(i) length(unique(s[i]))) & cf$m == apply(cc$idx, 1, function(i) length(unique(t[i])))) &&
    all(cf$class == cc$class) && all((cf$class == "mixed") == (cf$k > 1 & cf$m > 1)) &&
    vec(cf$pi_spatial + cf$pi_temporal + cf$pi_mixed, rep(1, nrow(cf))))
  part <- st6_spread_partition(p, cc$idx, bs)
  dx <- st6_design(p, cc$idx, bs)$x
  verify(paste("spread partition sums to native spread at order", q), all(vapply(bs$vars, function(v)
    near(unname(apply(part[[v]], 1:2, sum)), unname(dx[, paste0(v, ":S", 1:3)])), TRUE)))
}
bs <- st6_basis(p, seq_len(N))
z2 <- st6_design(p, all2$idx, bs)
E <- sweep(sweep(p$env, 2, bs$native$center), 2, bs$native$scale, "/")
verify("order-two position is the sum of standardized conditions", near(unname(z2$x[, paste0(bs$vars, ":P")]), unname(E[a, bs$vars] + E[b, bs$vars])))
# Native agreement for purely spatial combinations of one survey.
tt <- names(which.max(table(t))); ids <- which(t == as.numeric(tt))
sp <- t(combn(length(ids), 3))
nat <- zetaGDUM::ugdm_design(p$env[ids, ], sp)
basis_local <- list(native = nat$environment_basis, vars = colnames(p$env), unsupported = character())
loc <- st6_design(p, matrix(ids[sp], ncol = 3), basis_local)
verify("spatial design equals native MS-GDUM", near(unname(loc$x[, grep(":P$", colnames(loc$x))]), unname(nat$Xpos)) &&
       near(unname(loc$x[, grep(":S[123]$", colnames(loc$x))]), unname(nat$Xdir)))
p5 <- st5_responses(p, st5_support(p, "spatial", k = 3, budget = Inf))
d5 <- st6_dissimilarity(p, do.call(rbind, p5$rows$a))
verify("spatial responses equal the earlier native implementation", all(vapply(c("incidence", "turnover", "nestedness", "abundance", "occupancy", "numerical"),
       function(m) vec(d5[, m], p5$before[, m]), TRUE)))
onlyX <- st6_dissimilarity(pb, all2$idx)
verify("incidence works without abundance", near(onlyX[, 1:6], D[, 1:6]) && all(is.na(onlyX[, "abundance"])))
e0 <- st5_input(data.frame(site = c("a", "b", "c"), time = 1), abundance = rbind(c(0, 0, 0), c(0, 0, 0), c(1, 2, 0)))
de <- st6_dissimilarity(e0, rbind(c(1L, 2L), c(1L, 3L)))
verify("undefined denominators are NA", is.na(de[1, "incidence"]) && de[2, "incidence"] == 1 && all(is.na(de[2, c("turnover", "nestedness", "abundance")])))
# Reference frame without environment, abundance or coordinates.
verify("coordinates are optional and geography adds one nuisance term", !"space" %in% colnames(z2$x) &&
       "space" %in% colnames(st6_design(p, all2$idx, bs, coords = coords)$x))
hv <- st6_configuration(p, all2$idx[1:5, ], cbind(60 + coords[, 1], 20 + coords[, 2]), "haversine")
verify("haversine distances are positive kilometres", all(hv$G >= 0 & hv$G < 150) && nrow(hv) == 5)

# Sampling.
big <- st6_simulate(3, "joint", n = 12, times = 10, species = 30)
pj <- st5_input(big$records, incidence = big$incidence, env = big$env)
cs <- st6_combinations(pj, 3, 4000L, seed = 5)
freq <- function(cl) tabulate(as.vector(cs$idx[cs$class == cl, ]), 120)
verify("sampled inclusion is uniform within class", all(vapply(st6_classes, function(cl) suppressWarnings(chisq.test(freq(cl))$p.value) > 1e-4, TRUE)))
verify("sampled combinations have distinct members", all(apply(cs$idx, 1, anyDuplicated) == 0))
verify("strata receive the requested budget", all(table(cs$class)[c("mixed")] == 4000))
lg <- st6_combinations(pj, 2, 300L, lag = c(2, 4), seed = 2); cl <- st6_configuration(pj, lg$idx)
verify("lag restriction applies to distinct-time pairs", all(cl$L == 0 | (cl$L >= 2 & cl$L <= 4)))
fut <- pj$records$time >= 6
br <- st6_combinations(pj, 3, 300L, future = fut, seed = 4)
nf <- rowSums(matrix(fut[br$idx], nrow(br$idx)))
verify("bridging combinations join historical and future observations", all(nf > 0 & nf < 3) && !any(br$class == "spatial"))
ex <- st6_combinations(pj, 2, 10, exhaustive = TRUE, future = fut)
verify("bridging counts are exact", nrow(ex$idx) == sum(fut) * sum(!fut))
w <- st6_weights(cs$class, "balanced"); wn <- st6_weights(cs$class, "natural", setNames(cs$counts$natural_weight, cs$counts$class))
verify("balanced weights give equal class totals", vec(tapply(w, cs$class, sum), rep(1 / 3, 3)))
verify("natural weights give class totals proportional to space size", vec(tapply(wn, cs$class, sum), cs$counts$possible / sum(cs$counts$possible)))
verify("type selection and seeds", identical(st6_combinations(pj, 2, 50L, "temporal", seed = 1), st6_combinations(pj, 2, 50L, "temporal", seed = 1)) &&
       all(st6_combinations(pj, 2, 50L, "temporal")$class == "temporal"))

# Model.
cb <- st6_combinations(pj, 2, 500L, seed = 8); zj <- st6_data(pj, cb); bj <- st6_basis(pj, seq_len(120)); dj <- st6_design(pj, cb$idx, bj)
fit <- st6_fit(zj, dj, .001)
mu <- st6_predict(fit, dj)
wj <- st6_weights(zj$class)
XX <- st6_linear(fit, dj$x)
g <- drop(crossprod(XX, wj * (mu - zj$y))) + 2 * .001 * c(0, fit$total$coef[-1])
verify("fitted quasi-likelihood satisfies the stationarity equations", max(abs(g)) < 1e-4 && fit$total$convergence == 0)
verify("predictions lie in the unit interval", all(mu >= 0 & mu <= 1))
verify("joint design has full rank after standardization", fit$prep$rank == length(fit$columns))
verify("saturated endpoints are retained", { z0 <- zj; z0$y <- as.numeric(zj$y > median(zj$y)); f <- st6_fit(z0, dj, .01); all(is.finite(f$total$coef)) })
dd <- st6_design(pj, cb$idx, bj, deviations = TRUE)
f3 <- st6_fit(zj, dd, .001)
isd <- grepl("|", names(f3$prep$center), fixed = TRUE)
verify("deviation slopes, and only they, carry the stronger penalty", any(isd) && all(abs(f3$prep$shrink[isd]^2 - .1) < 1e-12) && all(f3$prep$shrink[!isd] == 1))
verify("site-constant predictors have no temporal spread", all(paste0("S1:S", 1:3, "|temporal") %in% f3$prep$constant))
for (m in c("spatial", "temporal", "forward")) {
  ff <- st6_folds(pj, m, 3L, big$blocks)
  key <- if (m == "spatial") pj$records$site else pj$records$time
  verify(paste("no held-out", if (m == "spatial") "site" else "date", "enters", m, "training"),
         all(vapply(ff, function(f) !any(key[f$train] %in% key[f$test]) && length(f$train) > 0, TRUE)) &&
         (m != "forward" || all(vapply(ff, function(f) max(pj$records$time[f$train]) < min(pj$records$time[f$test]), TRUE))))
}
v <- st6_validate(pj, 2, method = "forward", budget = 150L, test_budget = 100L, blocks = 3L, grid = c(.001, .1), deviations = TRUE)
verify("held-out combinations contain only held-out observations", all(vapply(v$folds, function(d) is.null(d$te) ||
  min(pj$records$time[d$te$z$idx]) > max(pj$records$time[d$tr$idx]), TRUE)))
verify("bridge tests reuse historical training only", all(vapply(v$folds, function(d) max(pj$records$time[d$tr$idx]) < max(pj$records$time[d$bridge$z$idx]), TRUE)))
imp <- st6_importance(v)
verify("importance is additive for every class and task", all(abs(tapply(imp$importance, imp[c("task", "fold", "class", "loss")], sum) -
  tapply(imp$total_improvement, imp[c("task", "fold", "class", "loss")], mean)) < 1e-10, na.rm = TRUE))
pn <- pj; pn$env[pn$records$time == 5, 1] <- NA
verify("basis uses training observations only", { b1 <- st6_basis(pj, 1:60); q <- pj; q$env[61:120, ] <- 99; identical(b1$native$center, st6_basis(q, 1:60)$native$center) })
verify("rows with missing environment are flagged, not imputed", { d <- st6_design(pn, cb$idx, st6_basis(pn, seq_len(120))); all(d$missing == (rowSums(matrix(pn$records$time[cb$idx] == 5, nrow(cb$idx))) > 0)) })

one <- st6_design(pj, cb$idx[7, , drop = FALSE], bj)
verify("single-combination designs", near(one$x, dj$x[7, , drop = FALSE]))

dc <- st6_design(pj, cb$idx, bj, curvature = TRUE, lag_by_type = TRUE)
verify("extended design keeps every original column", near(dc$x[, colnames(dj$x)], dj$x) && setequal(setdiff(colnames(dc$x), colnames(dj$x)), c("time_mixed", paste0(bj$vars, ":Q"))))
verify("extended design is permutation invariant", near(dc$x, st6_design(pj, cb$idx[, 2:1], bj, curvature = TRUE, lag_by_type = TRUE)$x))
verify("curvature is the sum of squared clamped conditions", { z <- .st6_spline(bj, "T1", pj$env[, "T1"])$z; vec(dc$x[, "T1:Q"], z[cb$idx[, 1]]^2 + z[cb$idx[, 2]]^2) })
verify("separate lag slope applies to mixed comparisons only", all(dc$x[cb$class != "mixed", "time_mixed"] == 0) && vec(dc$x[cb$class == "mixed", "time_mixed"], dc$x[cb$class == "mixed", "time"]))
# Expected dissimilarity used as simulation truth, against redrawn communities.
verify("simulation truth matches Monte Carlo redraws", {
  o <- st6_oracle_joint(big, pj, cb$idx); g <- big$truth
  h <- qnorm(plogis(g$predictor(pj$env))); k <- which(pj$records$site[cb$idx[, 1]] == pj$records$site[cb$idx[, 2]])[1:4]
  mc <- vapply(k, function(i) { a <- cb$idx[i, ]; r <- g$persistence^abs(diff(pj$records$time[a])); S <- ncol(h); n <- 3000
    z1 <- matrix(rnorm(n * S), n); z2 <- r * z1 + sqrt(1 - r^2) * matrix(rnorm(n * S), n)
    x <- z1 < rep(h[a[1], ], each = n); y <- z2 < rep(h[a[2], ], each = n); 1 - 2 * sum(x & y) / sum(x + y) }, 0)
  max(abs(mc - o[k])) < .006 })

# Local composition model.
lz <- st6_local_data(pb)
lb <- st5_basis(pb, lz); ld <- st6_local_design(pb, lz, lb)
lf <- st6_local_fit(lz, ld, 1e-3, 30); lp <- st6_local_predict(lf, ld)
verify("local contributions are nonnegative and sum to turnover", min(lz$phi, na.rm = TRUE) >= -1e-12 && vec(rowSums(lz$phi), lz$y))
verify("local composition predictions are nonnegative and bounded", min(lp$phi, na.rm = TRUE) >= 0 && max(lp$endpoint, na.rm = TRUE) <= 1 && vec(rowSums(lp$phi), lp$endpoint))
lv <- st6_local_validate(pb, lz, "temporal", grid = c(1e-4, 1e-2), splines = c(1, 30), blocks = 2L)
verify("local importance is additive", { im <- st6_local_importance(lv); all(abs(tapply(im$importance, im$response, sum) - tapply(im$total_improvement, im$response, mean)) < 1e-9, na.rm = TRUE) })

# Ecological process attribution.
tm <- p$times
pan <- colSums(!is.na(p$index)); i0 <- which.max(head(pan, -1) + pan[-1])
for (type in c("incidence", "abundance")) {
  q <- if (type == "incidence") pb else p
  h <- st6_anchored(q, tm[i0], tm[i0 + 1], draws = 6L)
  ok <- h$pairs$supported
  met <- dimnames(h$phi)[[2]]
  verify(paste("anchored additivity,", type), all(vapply(met, function(m) vec(rowSums(h$phi[ok, m, ]), h$observed[ok, m] - h$initial[ok, m]), TRUE)))
  verify(paste("anchored initial state is the same-time spatial dissimilarity,", type), {
    j <- match(h$pairs$site[ok], p$sites); i <- match(h$pairs$anchor[ok], p$sites)
    vec(h$initial[ok, "incidence"], st6_dissimilarity(q, cbind(p$index[cbind(i, i0)], p$index[cbind(j, i0)]))[, "incidence"]) })
  verify(paste("no attribution for unmatched sites,", type), !any(ok) || (all(is.na(h$phi[!ok, , ])) && all(is.finite(h$observed[!ok, "incidence"]))))
  reg <- which(!is.na(p$index[, i0]) & !is.na(p$index[, i0 + 1]))
  self <- st6_anchored(q, tm[i0], tm[i0 + 1], pairs = cbind(i = reg, j = reg), draws = 6L, seed = 15L)
  verify(paste("anchoring a site on itself gives zero initial distance and full local turnover,", type),
         all(self$initial[, "incidence"] == 0) && vec(rowSums(self$phi[, "incidence", ]), self$observed[, "incidence"]))
}
# With unambiguous masks, the self-anchored account must reproduce the Phase V local attribution.
un <- st5_simulate(8, 8, 30, 6, "expansion"); pu <- st5_input(un$records, incidence = un$abundance > 0)
lr <- st5_responses(pu, st5_support(pu, "local", budget = Inf), TRUE)
sel <- which(lr$rows$initial == 0)
self <- st6_anchored(pu, 0, 1, pairs = cbind(i = match(unlist(lr$rows$sites[sel]), pu$sites), j = match(unlist(lr$rows$sites[sel]), pu$sites)))
verify("self-anchored attribution equals local attribution", near(unname(self$phi[, "incidence", ]), unname(lr$phi[sel, "site_temporal_presence", ])))
verify("unmatched anchored pairs are exercised", { o <- st6_anchored(pb, tm[i0], tm[i0 + 1]); any(!o$pairs$supported) })
ch <- st5_responses(pb, st5_support(pb, "change", budget = Inf), TRUE)
zc <- st5_extract(ch, "incidence")
verify("matched spatial change is additive", vec(rowSums(zc$phi), (zc$y - zc$baseline) * ifelse(complete.cases(zc$phi), 1, NA)))
pm <- st6_process_model(TRUE)
bz <- st5_basis(pb, zc); dz <- pm$st5_design(pb, zc, bz); dz0 <- st6_process_model(FALSE)$st5_design(pb, zc, bz)
verify("process design keeps Phase V columns and adds T", near(dz$x[, colnames(dz0$x)], dz0$x) && sum(dz$columns$group == "local_reorganisation") == 12)
verify("five environmental feature blocks", setequal(unique(dz$columns$group), c("nuisance", "position", "spatial_spread", "directional_change", "change_spatial_spread", "local_reorganisation")))
pf <- st5_fit(zc, dz, .01); pp <- st5_predict(pf, zc, dz)
verify("coherent process predictions add to bounded change", vec(rowSums(pp$phi), pp$change) && all(pp$endpoint >= 0 & pp$endpoint <= 1))
ro <- st6_reorganisation(4, n = 20, episodes = 3, species = 60)
pr <- st5_input(ro$records, incidence = ro$incidence, env = ro$env)
su <- st5_support(pr, "change", windows = lapply(ro$windows, function(w) list(w[[1]], w[[2]])), budget = 10L)
for (j in seq_along(su)) su[[j]]$sets <- matrix(match(as.character(ro$partner), pr$sites), ncol = 2)
zr <- st5_extract(st5_responses(pr, su, TRUE), "incidence")
dr <- pm$st5_design(pr, zr, st5_basis(pr, zr))
verify("exchange keeps position and spread but not T", max(abs(dr$x[, grep("^E1:d[PS]", colnames(dr$x))])) < 1e-10 && max(dr$x[, "E1:T2"]) > .05)
verify("exchange experiment is pure balanced redistribution", max(abs(zr$phi[, c("expansion", "contraction")])) < 1e-12)
res <- data.frame(test = names(tests), passed = unlist(tests), row.names = NULL)
write_result(res, "mathematical_validation")
cat(sum(res$passed), "of", nrow(res), "checks passed\n")
if (!all(res$passed)) quit(status = 1)
