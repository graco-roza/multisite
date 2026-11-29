# Combination counts and coverage, spatial/temporal trajectories at every order, zero sharing and saturation, local gain and loss by lag.
source("docs/experimental/spatiotemporal/phase9_bird_monitoring/scripts/common.R"); library(data.table)
b <- st9_panel(); s <- st9_input(b); p <- s$p; xy <- s$coords[p$sites, , drop = FALSE]
ch <- read9("budget_choice"); Bd <- ch$budget[ch$kind == "dynamic"]; Bj <- ch$budget[ch$kind == "joint"]
yr <- p$records$time
cov <- rbindlist(lapply(c(2L, 3L, 4L, 6L), function(q) { cn <- st6_counts(p, q); cb <- st6_combinations(p, q, Bj, seed = 5L); idx <- cb$idx; cls <- cb$class
  rbindlist(lapply(names(cn), function(k) { used <- unique(as.vector(idx[cls == k, , drop = FALSE])); data.table(q, class = k, possible = cn[[k]], sampled = sum(cls == k), observations_covered = length(used) / nrow(p$x)) })) }))
write9(cov, "design_combinations")
traj <- function(z, key, type) { e <- z$endpoints; per <- split(seq_len(nrow(z$a)), z$rows$period)
  rbindlist(lapply(per, function(i) { r <- z$rows[i[1], ]; ph <- z$phi[i, , drop = FALSE]
    d <- data.table(key, initial = r$initial, final = r$final, rows = length(i), component = colnames(ph), mean = colMeans(ph, na.rm = TRUE), defined = colSums(is.finite(ph)))
    if (type == "change") { d[, `:=`(taxa = colMeans(z$taxa[i, , drop = FALSE], na.rm = TRUE), delta = mean(z$y[i] - z$baseline[i], na.rm = TRUE), D0 = mean(z$baseline[i], na.rm = TRUE), D1 = mean(z$y[i], na.rm = TRUE),
         zero_sharing = mean(e[i, "Z0"] == 0, na.rm = TRUE), raw_zeta = mean(e[i, "Z0"], na.rm = TRUE), richness = mean(e[i, "alpha0"], na.rm = TRUE))] }
    else if (type == "static") d[, `:=`(dissimilarity = mean(z$y[i], na.rm = TRUE), saturation = mean(z$y[i] >= .99, na.rm = TRUE), zero_sharing = mean(z$shared[i] == 0, na.rm = TRUE), raw_zeta = mean(z$shared[i], na.rm = TRUE))]
    d })) }
out <- list()
for (q in c(2L, 3L, 4L, 6L)) for (m in c("incidence", "relative")) for (sd in 1:3) {
  zs <- st8_data(p, q, "spatial", m, Bd, seed = 810L + sd); out$static[[length(out$static) + 1L]] <- traj(zs, data.table(q = q, metric = m, seed = sd, lag = NA_real_), "static")
  for (lag in c(1, 5, 10)) if (sd == 1L || lag == 1) { zc <- st8_data(p, q, "change", m, Bd, lag = lag, seed = 810L + sd); out$dynamic[[length(out$dynamic) + 1L]] <- traj(zc, data.table(q = q, metric = m, seed = sd, lag = lag), "change") }
  message(q, " ", m, " ", sd)
}
write9(rbindlist(out$static), "trajectory_static"); write9(rbindlist(out$dynamic), "trajectory_dynamic")
# Local gain and loss for every lag with at least one repeated site. Relative abundance has equal halves; the occupancy and numerical split is the Phase VI partition of the two communities.
loc <- rbindlist(fill = TRUE, lapply(1:19, function(l) rbindlist(fill = TRUE, lapply(c("incidence", "relative"), function(m) { z <- tryCatch(st8_data(p, 2L, "local", m, Inf, lag = l), error = function(e) NULL); if (is.null(z)) return(NULL)
  d <- data.table(lag = l, metric = m, pairs = nrow(z$a), sites = uniqueN(p$records$site[z$a[, 1]]), loss = mean(z$phi[, 1], na.rm = TRUE), gain = mean(z$phi[, 2], na.rm = TRUE), total = mean(z$y, na.rm = TRUE))
  if (m == "relative") { v <- st6_dissimilarity(p, cbind(z$a[, 1], z$b[, 1])); d[, `:=`(occupancy = mean(v[, "occupancy"], na.rm = TRUE), numerical = mean(v[, "numerical"], na.rm = TRUE))] }; d }))))
write9(loc, "local_by_lag")
zl <- st8_data(p, 2L, "local", "incidence", Inf, lag = 1); r <- z <- zl$rows
write9(rbindlist(lapply(c("incidence", "relative"), function(m) { z <- st8_data(p, 2L, "local", m, Inf, lag = 1); data.table(metric = m, initial = z$rows$initial, loss = z$phi[, 1], gain = z$phi[, 2], total = z$y)[, .(pairs = .N, loss = mean(loss, na.rm = TRUE), gain = mean(gain, na.rm = TRUE), total = mean(total, na.rm = TRUE)), .(metric, initial)] })), "local_annual")
cat("done\n")
