# Site-subsampling (delete-d jackknife) uncertainty for the Whittaker and zeta changes of every region. Sites, not combinations, are the resampled unit.
# n <= 12 sites: leave-one-site-out jackknife; otherwise 100 subsamples of ceil(0.8 n) sites with the delete-d variance  (n-d)/(d R) sum (theta_r - mean)^2.
source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R"); suppressMessages(library(data.table))
source("docs/experimental/spatiotemporal/phase12_blowes_benchmark/R/zeta12.R")
D <- Sys.getenv("ST12_DIR"); out <- "docs/experimental/spatiotemporal/phase12_blowes_benchmark/results/"
ends <- readRDS(file.path(D, "homog_endpoints.rds")); mats <- st12_region_mats(ends); reg <- fread(paste0(out, "region_endpoints.csv")); mats <- mats[reg$regional_level]
stat <- function(m, idx, q, dt) { X0 <- m$X0[idx, , drop = FALSE]; X1 <- m$X1[idx, , drop = FALSE]; a0 <- mean(rowSums(X0 > 0)); a1 <- mean(rowSums(X1 > 0)); g0 <- sum(colSums(X0 > 0) > 0); g1 <- sum(colSums(X1 > 0) > 0)
  rb <- (log(g1 / g0) - log(a1 / a0)) / dt; o0 <- st12_occupancy(X0, q); o1 <- st12_occupancy(X1, q); dtil <- (o1["D_tilde"] - o0["D_tilde"]) / dt
  z <- if (length(idx) >= q) st12_region_zeta(list(X0 = X0, X1 = X1, abundance = FALSE), q, 150L, 3L) else NULL
  c(r_beta = rb, dD_tilde = unname(dtil), dD = if (is.null(z)) NA_real_ else (z$D1 - z$D0) / dt, net = if (is.null(z)) NA_real_ else z$net / dt) }
res <- list(); set.seed(12)
for (nm in names(mats)) { m <- mats[[nm]]; n <- nrow(m$X0); dt <- reg[regional_level == nm, dt]
  subsets <- if (n <= 12) lapply(seq_len(n), function(i) setdiff(seq_len(n), i)) else replicate(100, sort(sample.int(n, ceiling(.8 * n))), simplify = FALSE)
  d <- n - length(subsets[[1]]); R <- length(subsets)
  for (q in c(2, 3, 4, 6)) { if (n < q) next
    full <- stat(m, seq_len(n), q, dt); if (length(subsets[[1]]) < q) { se <- rep(NA_real_, 4) } else { th <- t(vapply(subsets, function(s) stat(m, s, q, dt), numeric(4))); se <- sqrt(((n - d) / (d * R)) * colSums(sweep(th, 2, colMeans(th, na.rm = TRUE))^2, na.rm = TRUE)); if (n > 12) se <- sqrt(((n - d) / (d * R)) * apply(th, 2, function(x) sum((x - mean(x, na.rm = TRUE))^2, na.rm = TRUE))) else se <- sqrt(((n - 1) / n) * apply(th, 2, function(x) sum((x - mean(x, na.rm = TRUE))^2, na.rm = TRUE))) }
    res[[length(res) + 1]] <- data.frame(regional_level = nm, q, n_sites = n, dt, est_r_beta = full[1], se_r_beta = se[1], est_dD_tilde = full[2], se_dD_tilde = se[2], est_dD = full[3], se_dD = se[3], est_net = full[4], se_net = se[4]) } }
fwrite(rbindlist(res), paste0(out, "region_uncertainty.csv")); cat("rows", length(res), "\n")
