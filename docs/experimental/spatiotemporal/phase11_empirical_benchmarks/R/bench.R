# Generic benchmark runner. Reuses the frozen Phase VI-VIII implementations (st8_data, st8_validate, st8_joint); adds no new model.
st11_bind <- function(x) as.data.frame(data.table::rbindlist(x, fill = TRUE, use.names = TRUE))
st11_gross <- function(phi) { H <- -(phi[, "loss_hom"] + phi[, "gain_hom"]); F <- phi[, "loss_dif"] + phi[, "gain_dif"]; cbind(H = H, F = F, net = F - H) }
# Descriptive accounting of one change object: components, gross homogenisation/differentiation, shares, endpoints.
st11_describe <- function(p, z, tag) {
  if (is.null(z) || !nrow(z$phi)) return(NULL)
  phi <- z$phi; ok <- complete.cases(phi); phi <- phi[ok, , drop = FALSE]; g <- st11_gross(phi); e <- z$endpoints[ok, , drop = FALSE]
  recon <- max(abs(rowSums(phi) - (e[, "D1"] - e[, "D0"])))
  sgn <- all(phi[, "loss_hom"] <= 1e-12) && all(phi[, "gain_hom"] <= 1e-12) && all(phi[, "loss_dif"] >= -1e-12) && all(phi[, "gain_dif"] >= -1e-12)
  Hm <- mean(g[, "H"]); Fm <- mean(g[, "F"])
  data.frame(tag, contrasts = nrow(phi), D0 = mean(e[, "D0"]), D1 = mean(e[, "D1"]), net = mean(g[, "net"]), gross_hom = Hm, gross_dif = Fm,
    loss_hom = mean(phi[, 1]), loss_dif = mean(phi[, 2]), gain_hom = mean(phi[, 3]), gain_dif = mean(phi[, 4]),
    share_loss_in_hom = if (Hm > 0) mean(phi[, 1]) / -Hm else NA, share_gain_in_hom = if (Hm > 0) mean(phi[, 3]) / -Hm else NA,
    share_loss_in_dif = if (Fm > 0) mean(phi[, 2]) / Fm else NA, share_gain_in_dif = if (Fm > 0) mean(phi[, 4]) / Fm else NA,
    richness0 = mean(e[, "alpha0"]), richness1 = mean(e[, "alpha1"]), raw_zeta0 = mean(e[, "Z0"]), raw_zeta1 = mean(e[, "Z1"]),
    max_identity_error = recon, signs_ok = sgn, mean_lag = mean(z$rows$lag[ok]))
}
st11_trajectory <- function(p, q, metric, budget, label) {
  z <- tryCatch(st8_data(p, q, "spatial", metric, budget, seed = 7), error = function(e) NULL)
  if (is.null(z) || !nrow(z$phi)) return(NULL)
  alpha <- vapply(seq_len(nrow(z$a)), function(i) mean(rowSums(p$x)[z$a[i, ]]), 0)
  d <- data.frame(year = z$rows$initial, D = z$y, p1 = z$phi[, 1], p2 = z$phi[, 2], shared = if (!is.null(z$shared)) z$shared else NA, alpha = alpha)
  r <- aggregate(. ~ year, d, mean); n <- as.vector(table(d$year)[as.character(r$year)])
  colnames(r)[3:4] <- if (metric == "incidence") c("turnover", "nestedness") else c("occupancy", "numerical")
  data.frame(support = label, q = q, metric = metric, r, combos = n)
}
# Trend of the yearly spatial dissimilarity: OLS slope per decade and a site-block bootstrap-free yearly summary.
st11_trend <- function(tr) {
  do.call(rbind, lapply(split(tr, interaction(tr$support, tr$q, tr$metric, drop = TRUE)), function(d) {
    f <- summary(lm(D ~ year, d)); data.frame(d[1, c("support", "q", "metric")], years = nrow(d), slope_per_decade = 10 * coef(f)[2, 1],
      se_per_decade = 10 * coef(f)[2, 2], r2 = f$r.squared, p = coef(f)[2, 4], first = d$D[1], last = tail(d$D, 1)) }))
}
st11_bench <- function(p, xy, name, orders = c(2L, 3L, 4L, 6L), lags = c(1, 10), core = NULL, budget = 400L, outdir = "docs/experimental/spatiotemporal/phase11_empirical_benchmarks/results",
                       validate = TRUE, joint = TRUE, seed = 11L) {
  save <- function(x, n) if (!is.null(x) && nrow(x)) data.table::fwrite(x, file.path(outdir, paste0(name, "_", n, ".csv")))
  geo <- local({ z <- order(xy[, 1], xy[, 2]); v <- integer(nrow(xy)); v[z] <- cut(seq_along(z), 3, labels = FALSE); setNames(v, rownames(xy)) })
  rn <- .st6_seeded(9031, setNames(sample(rep(1:3, length.out = length(p$sites))), p$sites))
  save(data.frame(observations = nrow(p$x), sites = length(p$sites), times = length(p$times), taxa = ncol(p$x), mean_richness = mean(rowSums(p$x)),
                  first = min(p$times), last = max(p$times)), "counts")
  tr <- list(); ch <- list(); yr <- list(); fits <- list(); imp <- list(); sc <- list(); jimp <- list(); jsc <- list()
  for (q in orders) for (metric in c("incidence", "relative")) {
    message(name, " q=", q, " ", metric)
    tr[[length(tr) + 1]] <- st11_trajectory(p, q, metric, budget, "all")
    if (!is.null(core)) tr[[length(tr) + 1]] <- st11_trajectory(core, q, metric, budget, "matched")
    for (lg in lags) {
      z <- tryCatch(st8_data(p, q, "change", metric, if (q == 2L) Inf else budget, lag = lg, seed = seed), error = function(e) NULL)
      d <- st11_describe(p, z, paste0("lag", lg)); if (!is.null(d)) ch[[length(ch) + 1]] <- cbind(q = q, metric = metric, lag = lg, d)
      if (lg == 1 && !is.null(z) && nrow(z$phi)) {                          # annual transitions
        g <- st11_gross(z$phi); a <- data.frame(initial = z$rows$initial, z$phi, g, D0 = z$endpoints[, "D0"], D1 = z$endpoints[, "D1"])
        yr[[length(yr) + 1]] <- cbind(q = q, metric = metric, aggregate(. ~ initial, a, mean, na.action = na.pass))
      }
    }
    if (validate && q %in% c(2L, 3L, 4L, 6L)) {
      z <- tryCatch(st8_data(p, q, "change", metric, if (q == 2L) Inf else budget, lag = 1, seed = seed), error = function(e) NULL)
      if (!is.null(z) && nrow(z$phi) > 20) for (m in c("temporal", "forward", "spatial", "geographic")) {
        if (q > 3L && m != "temporal") next
        v <- tryCatch(st8_validate(p, z, method = if (m == "geographic") "spatial" else m, site_blocks = if (m == "geographic") geo else rn, coords = xy), error = function(e) { message("validate failed: ", conditionMessage(e)); NULL })
        if (!is.null(v) && nrow(v$importance)) { imp[[length(imp) + 1]] <- cbind(q = q, metric = metric, validation = m, task = "dynamic", v$importance); sc[[length(sc) + 1]] <- cbind(q = q, metric = metric, validation = m, task = "dynamic", v$scores) }
      }
      s <- tryCatch(st8_data(p, q, "spatial", metric, budget, seed = seed), error = function(e) NULL)
      if (!is.null(s) && nrow(s$phi) > 20) for (m in c("temporal", "spatial")) {
        v <- tryCatch(st8_validate(p, s, method = m, site_blocks = rn, coords = xy), error = function(e) NULL)
        if (!is.null(v) && nrow(v$importance)) { imp[[length(imp) + 1]] <- cbind(q = q, metric = metric, validation = m, task = "static", v$importance); sc[[length(sc) + 1]] <- cbind(q = q, metric = metric, validation = m, task = "static", v$scores) }
      }
    }
    if (joint && metric == "incidence") for (m in c("temporal", "spatial")) {
      j <- tryCatch(st8_joint(p, q, "incidence", method = m, site_blocks = rn, coords = xy, budget = budget), error = function(e) { message("joint failed: ", conditionMessage(e)); NULL })
      if (!is.null(j) && nrow(j$importance)) { jimp[[length(jimp) + 1]] <- cbind(q = q, j$importance); jsc[[length(jsc) + 1]] <- cbind(q = q, j$scores) }
    }
  }
  trj <- st11_bind(tr); save(trj, "spatial_trajectory"); save(st11_trend(trj), "spatial_trend")
  save(st11_bind(ch), "change_components"); save(st11_bind(yr), "annual_transitions")
  save(st11_bind(imp), "importance"); save(st11_bind(sc), "scores"); save(st11_bind(jimp), "joint_importance"); save(st11_bind(jsc), "joint_scores")
  invisible(NULL)
}
