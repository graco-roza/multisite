# Fit the package's pairwise spatiotemporal model (st_model, lambda = 0, in sample, no cross-validation) to each basin with complete TREAM community data.
# Community: family-level incidence (the resolution that best reproduces the published Bray-Curtis, see 02_reproduce_beta.R). Predictors: the original land-cover variables
# (urb.full, crop.full, tree.full; site-year). eqr is excluded because it is derived partly from the community. temp.change is a basin-level slope (constant within a basin), so it
# cannot vary within a basin and is left for the among-basin step. Space: the site coordinates supplied in the environment table.
suppressMessages({library(data.table); pkgload::load_all(".", quiet = TRUE)})
B <- Sys.getenv("BENCH_DATA"); f6 <- file.path(B, "dataset6_european_river_invertebrates/figshare-29820404"); t7 <- file.path(B, "dataset7_tream_bagit/data"); out <- "dev/benchmarks/dataset6_european_rivers/results"
env <- fread(file.path(f6, "Environmental data per site and year.csv")); env[, site := as.character(site)]
cov <- fread(file.path(out, "basin_coverage.csv")); complete <- cov[complete == TRUE, basin]
tx <- fread(file.path(t7, "TREAM_allTaxa.csv")); setnames(tx, "site_id", "site"); tx[, site := as.character(site)]; tx <- tx[abundance > 0]
tx[, fam := fifelse(Family %in% c("", NA), Group, Family)]
fit_basin <- function(b) {
  e <- env[basin == b]; key <- unique(e[, .(site, year)])
  d <- merge(key, tx[, .(site, year, fam, abundance)], by = c("site", "year"))[, .(abundance = sum(abundance)), by = .(site, year, fam)]
  W <- dcast(d, site + year ~ fam, value.var = "abundance", fill = 0)
  comm <- as.data.frame(W); pred <- as.data.frame(merge(W[, .(site, year)], e[, .(site, year, urb.full, crop.full, tree.full)], by = c("site", "year")))
  sp <- as.data.frame(unique(e[, .(site, lon = longitude, lat = latitude)])); rownames(sp) <- sp$site; sp$site <- NULL
  cb <- st_combinations(comm, pred, space = sp, time = "year", q = 2, budget = 500, seed = 1)
  m <- suppressWarnings(st_model(~ ., cb, lambda = 0))
  list(row = data.table(basin = b, country = e$country[1], sites = uniqueN(e$site), years = uniqueN(e$year), communities = nrow(comm), families = ncol(comm) - 2L,
                        combos = nrow(cb$idx), usable = sum(is.finite(cb$y)), converged = m$fit$fit$total$convergence == 0,
                        R2_spatial = m$r2[["spatial"]], R2_temporal = m$r2[["temporal"]], R2_mixed = m$r2[["mixed"]], R2_overall = m$r2[["overall"]]),
       coef = data.table(basin = b, term = names(m$coefficients), estimate = unname(m$coefficients)),
       eff = { x <- st_effects(m); list(spread = as.data.table(x$spread)[draw == 0, .(basin = b, total = total[1]), by = predictor], pos = as.data.table(x$position)[draw == 0, .(basin = b, predictor, position, value)]) })
}
r <- lapply(complete, function(b) tryCatch(fit_basin(b), error = function(e) { message(b, ": ", conditionMessage(e)); NULL }))
names(r) <- complete; ok <- Filter(Negate(is.null), r)
fits <- rbindlist(lapply(ok, `[[`, "row")); fwrite(fits, file.path(out, "package_model_fit_by_basin.csv")); print(fits[order(-R2_overall)], nrows = 40)
fwrite(rbindlist(lapply(ok, `[[`, "coef")), file.path(out, "package_model_coefficients.csv"))
sp <- rbindlist(lapply(ok, function(x) x$eff$spread)); po <- rbindlist(lapply(ok, function(x) x$eff$pos)); fwrite(sp, file.path(out, "package_model_spread_by_basin.csv")); fwrite(po, file.path(out, "package_model_position_by_basin.csv"))
cat("\nbasins fitted:", nrow(fits), "of", length(complete), "| failed:", setdiff(complete, names(ok)), "\n")
cat("median R2 by class:\n"); print(round(fits[, lapply(.SD, median, na.rm = TRUE), .SDcols = patterns("^R2")], 3))
cat("spread (curve maximum, link scale): median and share of basins > 0\n"); print(sp[, .(median = round(median(total), 3), share_positive = round(mean(total > 0), 2), n = .N), by = predictor])
cat("position effect (high-SD contrast): median and share > 0\n"); print(po[, .(median = round(median(value), 3), share_positive = round(mean(value > 0), 2), n = .N), by = .(predictor, position)])
