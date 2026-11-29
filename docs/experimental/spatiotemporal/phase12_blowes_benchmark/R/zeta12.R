# Region-level higher-order zeta accounting for a metacommunity observed at two endpoints. Uses the unchanged Phase VIII accounting (st8_account).
st12_region_mats <- function(ends, metric_abund = c("abundance", "density", "relative abundance")) {
  d <- data.table::as.data.table(ends)[, .(value = sum(value)), by = .(regional_level, local, fyear, species, metric)]
  split(d, by = "regional_level", keep.by = FALSE) |> lapply(function(r) {
    sites <- sort(intersect(unique(r$local[r$fyear == "start"]), unique(r$local[r$fyear == "end"]))); sp <- sort(unique(r$species)); met <- r$metric[1]
    mk <- function(f) { m <- matrix(0, length(sites), length(sp), dimnames = list(sites, sp)); z <- r[fyear == f & local %in% sites]; m[cbind(match(z$local, sites), match(z$species, sp))] <- z$value; m }
    list(X0 = mk("start"), X1 = mk("end"), metric = met, abundance = met %in% metric_abund)
  })
}
# Exact occupancy identities: mean raw zeta over all q-subsets = sum_s choose(k_s,q)/choose(n,q); Whittaker beta = gamma/alpha = 1/mean(k_s/n) (over occupied species).
st12_occupancy <- function(X, q) { P <- (X > 0) * 1; n <- nrow(P); k <- colSums(P); k <- k[k > 0]; alpha <- mean(rowSums(P)); gamma <- length(k)
  zeta <- sum(choose(k, q)) / choose(n, q); c(n = n, alpha = alpha, gamma = gamma, beta_W = gamma / alpha, beta_W_occupancy = 1 / mean(k / n), zeta = zeta, D_tilde = 1 - zeta / alpha) }
st12_region_zeta <- function(m, q, budget = 1000L, seed = 1L) {
  n <- nrow(m$X0); if (n < q) return(NULL)
  x <- rbind(m$X0, m$X1); sets <- .st6_seeded(seed, st8_sets(n, q, budget)); enumerated <- choose(n, q) <= budget
  out <- list()
  for (metric in c("incidence", if (m$abundance) "relative")) {
    z <- st8_account(x, sets, sets + n, metric); ok <- complete.cases(z$four); if (!any(ok)) next
    phi <- z$four[ok, , drop = FALSE]; e <- z$endpoint[ok, , drop = FALSE]; H <- -(phi[, 1] + phi[, 3]); F <- phi[, 2] + phi[, 4]
    out[[metric]] <- data.frame(metric, q, combos = sum(ok), enumerated, D0 = mean(e[, "D0"]), D1 = mean(e[, "D1"]), zero0 = mean(e[, "Z0"] == 0), zero1 = mean(e[, "Z1"] == 0),
      Z0 = mean(e[, "Z0"]), Z1 = mean(e[, "Z1"]), alpha0c = mean(e[, "alpha0"]), alpha1c = mean(e[, "alpha1"]), loss_hom = mean(phi[, 1]), loss_dif = mean(phi[, 2]), gain_hom = mean(phi[, 3]), gain_dif = mean(phi[, 4]),
      H = mean(H), F = mean(F), net = mean(F - H), identity_error = max(abs(rowSums(phi) - (e[, "D1"] - e[, "D0"]))))
  }
  do.call(rbind, out)
}
