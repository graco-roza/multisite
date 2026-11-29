# Higher-order zeta dissimilarity and Tatsumi accounting for every rebuilt region (orders 2, 3, 4, 6); exact occupancy identities; seed convergence.
source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R"); suppressMessages(library(data.table))
source("docs/experimental/spatiotemporal/phase12_blowes_benchmark/R/zeta12.R")
D <- Sys.getenv("ST12_DIR"); out <- "docs/experimental/spatiotemporal/phase12_blowes_benchmark/results/"
ends <- readRDS(file.path(D, "homog_endpoints.rds")); mats <- st12_region_mats(ends); reg <- fread(paste0(out, "region_endpoints.csv")); mats <- mats[reg$regional_level]
BUD <- as.integer(Sys.getenv("ST12_BUDGET", "1500")); res <- list(); occ <- list()
for (nm in names(mats)) { m <- mats[[nm]]; r <- reg[regional_level == nm]
  for (q in c(1, 2, 3, 4, 6)) { o0 <- st12_occupancy(m$X0, q); o1 <- st12_occupancy(m$X1, q)
    occ[[length(occ) + 1]] <- data.frame(regional_level = nm, q, n = o0["n"], alpha0 = o0["alpha"], alpha1 = o1["alpha"], gamma0 = o0["gamma"], gamma1 = o1["gamma"], beta_W0 = o0["beta_W"], beta_W1 = o1["beta_W"],
      beta_W_occ0 = o0["beta_W_occupancy"], zeta0 = o0["zeta"], zeta1 = o1["zeta"], D_tilde0 = o0["D_tilde"], D_tilde1 = o1["D_tilde"]) }
  for (q in c(2, 3, 4, 6)) { a <- st12_region_zeta(m, q, BUD, 1L); if (is.null(a)) next
    b <- st12_region_zeta(m, q, BUD, 2L); a$D0_seed2 <- b$D0[match(a$metric, b$metric)]; a$D1_seed2 <- b$D1[match(a$metric, b$metric)]
    res[[length(res) + 1]] <- data.frame(regional_level = nm, n_sites = nrow(m$X0), dt = r$dt, abundance_region = m$abundance, a) } }
res <- rbindlist(res); occ <- rbindlist(occ); fwrite(res, paste0(out, "region_zeta.csv")); fwrite(occ, paste0(out, "region_occupancy.csv"))
# identity check on regions small enough to enumerate every subset
chk <- res[metric == "incidence" & enumerated == TRUE]; o <- occ[q %in% c(2, 3, 4, 6)]; j <- merge(chk, o, by.x = c("regional_level", "q"), by.y = c("regional_level", "q"))
fwrite(data.frame(regions_checked = nrow(j), max_abs_zeta_diff = max(abs(j$Z0 - j$zeta0), abs(j$Z1 - j$zeta1)), max_abs_beta_W_diff = max(abs(occ$beta_W0 - occ$beta_W_occ0)), max_identity_error = max(res$identity_error), max_seed_diff_D0 = max(abs(res$D0 - res$D0_seed2)), median_seed_diff_dD = median(abs((res$D1 - res$D0) - (res$D1_seed2 - res$D0_seed2)))), paste0(out, "identity_checks.csv"))
print(fread(paste0(out, "identity_checks.csv"))); print(res[, .N, .(metric, q)])
