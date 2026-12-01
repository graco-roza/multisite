# Descriptive comparison with the published patterns (no significance tests): (1) does the per-basin net change from the decomposition track the published per-basin trend in taxonomic beta;
# (2) do the per-basin net, homogenising and differentiating change line up with the basin-level stress gradients (temperature slope, land cover, EQR), in the direction the paper reports.
# EQR is used here only to reproduce its published association; it is not a predictor of the model.
suppressMessages(library(data.table)); B <- "/Users/graco-roza/Library/CloudStorage/OneDrive-UniversityofHelsinki/Admin/Academic-History/Post-graduation-UERJ/Doutorado/Capitulo IV/benchmark_data"; out <- "dev/benchmarks/dataset6_european_rivers/results"
env <- fread(file.path(B, "dataset6_european_river_invertebrates/figshare-29820404/Environmental data per site and year.csv")); bb <- fread(file.path(B, "dataset6_european_river_invertebrates/figshare-29820404/Beta diversity by basin and year.csv"))
slope <- bb[, .(published_slope = coef(lm(tax_bray ~ I(year - mean(year))))[2]), by = basin]
stress <- env[, .(temp_change = temp.change[1], urban = mean(urb.full, na.rm = TRUE), crop = mean(crop.full, na.rm = TRUE), forest = mean(tree.full, na.rm = TRUE), eqr = mean(eqr, na.rm = TRUE)), by = basin]
rows <- list()
for (nm in c("annual", "adjacent", "five_year")) {
  d <- fread(file.path(out, paste0("decomposition_basins_", nm, ".csv"))); setnames(d, "metacommunity", "basin"); d[, lag := ifelse(lag > 0, lag, 1)]
  per_year <- d[, .(basin, N_per_year = N / lag, H_per_year = H / lag, F_per_year = F / lag, C)]
  m <- Reduce(function(a, b) merge(a, b, by = "basin"), list(per_year, slope, stress)); cat("\n==", nm, "| basins:", nrow(m), "\n")
  sp <- function(x, y) c(rho = suppressWarnings(cor(x, y, method = "spearman", use = "complete")), same_sign = mean(sign(x) == sign(y), na.rm = TRUE))
  r1 <- sp(m$N_per_year, m$published_slope); cat("net change per year vs published per-basin trend in taxonomic beta: rho =", round(r1[1], 3), "| same sign in", round(100 * r1[2]), "% of basins\n")
  rows[[length(rows) + 1]] <- data.table(interval = nm, comparison = "net change per year vs published taxonomic beta trend", expected_direction = "positive", rho = r1[1], share_same_sign = r1[2], basins = nrow(m))
  exp_dir <- c(temp_change = "negative", urban = "negative", crop = "negative", forest = "positive", eqr = "positive")   # published: more stress -> homogenisation (more negative net change)
  for (v in names(exp_dir)) for (resp in c("N_per_year", "H_per_year", "F_per_year")) { r <- sp(m[[resp]], m[[v]])[1]
    rows[[length(rows) + 1]] <- data.table(interval = nm, comparison = paste(resp, "vs", v), expected_direction = if (resp == "N_per_year") exp_dir[[v]] else if (resp == "H_per_year") ifelse(exp_dir[[v]] == "negative", "positive", "negative") else exp_dir[[v]], rho = r, share_same_sign = NA_real_, basins = nrow(m)) }
  print(rbindlist(rows)[interval == nm & grepl("N_per_year", comparison)][, .(comparison, expected_direction, rho = round(rho, 3))])
}
res <- rbindlist(rows); res[, agrees := fifelse(is.na(rho), NA, (rho > 0) == (expected_direction == "positive"))]; fwrite(res, file.path(out, "published_pattern_reproduction.csv"))
cat("\nAgreement with the published direction (net change vs stress gradients; descriptive, 34 basins):\n"); print(res[grepl("^N_per_year", comparison), .(interval, comparison, expected_direction, rho = round(rho, 3), agrees)])
