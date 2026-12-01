# Zeta order: q = 2, 3, 4 sites per combination, lakes, all pairs of decades, all combinations.
source("dev/benchmarks/common.R"); B <- "/Users/graco-roza/Library/CloudStorage/OneDrive-UniversityofHelsinki/Admin/Academic-History/Post-graduation-UERJ/Doutorado/Capitulo IV/benchmark_data"; f <- file.path(B, "dataset2_finnish_lake_macrophytes/raw")
mac <- read.csv2(file.path(f, "Lindholm_et_al_2019_Ecography_Macrophytes_1940_2010.csv"), row.names = 1, check.names = FALSE); env <- read.csv2(file.path(f, "Lindholm_et_al_2019_Ecography_Environmental_variables_1940_2010.csv"), row.names = 1, check.names = FALSE)
stopifnot(identical(rownames(mac), rownames(env))); names(env) <- make.names(names(env)); code <- sub(".*(\\d\\d)$", "\\1", rownames(mac)); lake <- sub("(\\d\\d)$", "", rownames(mac))
year <- c("40" = 1940, "70" = 1970, "90" = 1990, "00" = 2000, "10" = 2010)[code]; cat("lakes:", length(unique(lake)), "| decades:", paste(sort(unique(year)), collapse = " "), "| species:", ncol(mac), "| rows:", nrow(mac), "\n")
cat("time-invariant check (max within-lake range): elevation", max(tapply(env$Elevation, lake, function(x) diff(range(x)))), "depth", max(tapply(env$Depth, lake, function(x) diff(range(x)))), "area", round(max(tapply(env$Area, lake, function(x) diff(range(x)))), 3), "\n")
# Data fix: elevation is a fixed lake property, but the 2010s rows hold placeholders (1.0, 0) instead of the lake elevation (e.g. Ahost 98.2-98.3 m in the other decades). Replace every lake-decade value by the median of the lake's plausible values.
bad <- env$Elevation < 20; cat("implausible elevations (< 20 m):", sum(bad), "rows, decades:", paste(sort(unique(year[bad])), collapse = " "), "\n"); env$Elevation <- ave(ifelse(bad, NA, env$Elevation), lake, FUN = function(x) median(x, na.rm = TRUE)); stopifnot(!anyNA(env$Elevation))
comm <- data.frame(site = lake, year = as.numeric(year), mac, check.names = FALSE, row.names = NULL); comm <- comm[rowSums(mac) > 0, ]
pred <- data.frame(site = lake, year = as.numeric(year), pH = env$pH, Secchi = env$Secchi, Agriculture = env$Agriculture, Built_area = env$Built.area, Ditches = env$Ditches, Elevation = env$Elevation, Depth = env$Depth, Area = env$Area)
sp <- data.frame(X = env$X[year == 1940], Y = env$Y[year == 1940], row.names = lake[year == 1940])

order_test <- function(tag, comm, pred, space, space.type, formula, time, qs = 2:4, budget = Inf, B = 50) {
  do.call(rbind, lapply(qs, function(q) {
    tr <- st_transitions(comm, pred, space = space, space.type = space.type, time = time, interval = all_lags(comm, time), q = q, budget = budget, seed = 1)
    top <- st_decompose(tr); top <- if (!is.null(top$overall)) top$overall else top$metacommunity
    nu <- st_null(tr, "stationary", B = B, cores = 2); pn <- st_null(tr, "permute_dates", B = B, cores = 2); g <- function(n, qq) n$envelope[n$envelope$quantity == qq, ]
    m <- suppressWarnings(st_change_model(formula, tr)); ct <- st_contributions(m); dv <- m$derived
    cat("q =", q, "| combinations:", nrow(tr$a), "\n")
    data.frame(dataset = tag, q = q, combinations = nrow(tr$a), A = top$A, A_floor = g(nu, "A")$null_mean, A_over_floor = top$A / g(nu, "A")$null_mean, N = top$N, N_sampling_lo = g(nu, "N")$null_lower, N_sampling_hi = g(nu, "N")$null_upper,
      C = top$C, C_sampling_mean = g(nu, "C")$null_mean, N_slope = g(pn, "N_lag_slope")$observed, N_slope_perm_lo = g(pn, "N_lag_slope")$null_lower, N_slope_perm_hi = g(pn, "N_lag_slope")$null_upper,
      R2_A = dv$R2_full[dv$response == "A"], dR2_env_A = dv$dR2_env[dv$response == "A"], D2_env_mean = mean(m$deviance$D2_env), K_over_Genv = ct$compensation$K_total[1] / ct$compensation$G_env[1])
  }))
}
r <- order_test("lakes", comm, pred, sp, "xy", ~ pH + Agriculture + Built_area + Secchi + Ditches + Elevation, "year"); print(t(r)); data.table::fwrite(r, "dev/benchmarks/dataset2_finnish_lake_macrophytes/results/zeta_order_comparison.csv")
