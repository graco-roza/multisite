# One European model for Dataset 6: combinations of sites are formed only within each original basin; every basin, pair of dates and combination is weighted equally.
# Community: family-level incidence from TREAM for the 34 basins with complete community data. Predictors: urb.full, crop.full, tree.full (site-year) and temp.change (a basin-level
# temperature slope, constant within a basin, so it enters through its initial position). EQR is excluded because it is derived partly from the community.
# lambda = 0, in sample, no cross-validation.
suppressMessages({library(data.table); pkgload::load_all(".", quiet = TRUE)})
B <- Sys.getenv("BENCH_DATA"); f6 <- file.path(B, "dataset6_european_river_invertebrates/figshare-29820404"); t7 <- file.path(B, "dataset7_tream_bagit/data"); out <- "dev/benchmarks/dataset6_european_rivers/results"
dir.create(file.path(out, "figures"), showWarnings = FALSE)
env <- fread(file.path(f6, "Environmental data per site and year.csv")); env[, site := as.character(site)]
cov <- fread(file.path(out, "basin_coverage.csv")); complete <- cov[complete == TRUE, basin]; env <- env[basin %in% complete]
tx <- fread(file.path(t7, "TREAM_allTaxa.csv")); setnames(tx, "site_id", "site"); tx[, site := as.character(site)]; tx <- tx[abundance > 0]; tx[, fam := fifelse(Family %in% c("", NA), Group, Family)]
d <- merge(unique(env[, .(site, year, basin)]), tx[, .(abundance = sum(abundance)), by = .(site, year, fam)], by = c("site", "year"))
W <- dcast(d, site + year + basin ~ fam, value.var = "abundance", fill = 0); comm <- as.data.frame(W)
pred <- as.data.frame(env[, .(site, year, urb.full, crop.full, tree.full, temp.change)]); pred <- pred[!duplicated(pred[c("site", "year")]), ]
sp <- as.data.frame(unique(env[, .(site, lon = longitude, lat = latitude)])); rownames(sp) <- sp$site; sp$site <- NULL
cat("communities:", nrow(comm), "| families:", ncol(comm) - 3, "| basins:", uniqueN(comm$basin), "| sites:", uniqueN(comm$site), "\n")
intervals <- list(adjacent = "adjacent", annual = 1, five_year = 5, ten_year = 10); res <- list()
for (nm in names(intervals)) {
  tr <- tryCatch(st_transitions(comm, pred, space = sp, time = "year", metacommunity = "basin", interval = intervals[[nm]], q = 2, budget = 300, seed = 1), error = function(e) { message(nm, ": ", conditionMessage(e)); NULL })
  if (is.null(tr)) next
  cat("\n=====", nm, "|", nrow(tr$a), "combinations,", length(unique(tr$rows$metacommunity)), "basins,", length(unique(tr$rows$period)), "contrasts\n")
  dec <- st_decompose(tr); m <- tryCatch(suppressWarnings(st_change_model(~ ., tr)), error = function(e) { message(nm, " model: ", conditionMessage(e)); NULL })
  r <- list(tr = tr, dec = dec, model = m)
  if (!is.null(m)) { r$resp <- tryCatch(st_response(m), error = function(e) NULL); r$ct <- tryCatch(st_contributions(m), error = function(e) NULL); print(m) }
  res[[nm]] <- r
  fwrite(dec$combinations[, c("metacommunity", "period", "initial", "final", "lag", "D0", "D1", "LH", "LD", "GH", "GD", "H", "F", "N", "A", "K", "C")], file.path(out, paste0("dynamic_components_", nm, ".csv")))
  fwrite(dec$contrasts, file.path(out, paste0("decomposition_contrasts_", nm, ".csv"))); fwrite(dec$metacommunity, file.path(out, paste0("decomposition_basins_", nm, ".csv"))); fwrite(dec$overall, file.path(out, paste0("decomposition_overall_", nm, ".csv")))
  if (!is.null(m)) { fwrite(m$coefficients, file.path(out, paste0("model_coefficients_", nm, ".csv"))); fwrite(m$deviance, file.path(out, paste0("deviance_explained_", nm, ".csv"))); fwrite(m$derived, file.path(out, paste0("derived_R2_", nm, ".csv")))
    fwrite(m$diagnostics, file.path(out, paste0("model_diagnostics_", nm, ".csv"))); fwrite(m$splines, file.path(out, paste0("spline_parameters_", nm, ".csv"))) }
  if (!is.null(r$resp)) { fwrite(r$resp$curves, file.path(out, paste0("response_curves_", nm, ".csv"))); fwrite(r$resp$contrasts, file.path(out, paste0("response_contrasts_", nm, ".csv"))); fwrite(r$resp$status, file.path(out, paste0("response_status_", nm, ".csv"))) }
  if (!is.null(r$ct)) { fwrite(r$ct$by_contrast, file.path(out, paste0("contributions_contrast_", nm, ".csv"))); fwrite(r$ct$by_metacommunity, file.path(out, paste0("contributions_basin_", nm, ".csv"))); fwrite(r$ct$by_overall, file.path(out, paste0("contributions_overall_", nm, ".csv")))
    fwrite(r$ct$compensation, file.path(out, paste0("compensation_", nm, ".csv"))); fwrite(r$ct$pairs, file.path(out, paste0("compensation_pairs_", nm, ".csv"))); fwrite(r$ct$diagnostics, file.path(out, paste0("contribution_diagnostics_", nm, ".csv"))); print(r$ct) }
  png(file.path(out, "figures", paste0("fig1_trajectory_", nm, ".png")), 1800, 700, res = 200); plot(dec); dev.off()
  if (!is.null(m)) { png(file.path(out, "figures", paste0("fig6_performance_", nm, ".png")), 1800, 700, res = 200); plot(m); dev.off() }
  if (!is.null(r$resp) && nrow(r$resp$curves)) { png(file.path(out, "figures", paste0("fig2_response_", nm, ".png")), 2200, 1600, res = 200); plot(r$resp); dev.off() }
  if (!is.null(r$ct)) { png(file.path(out, "figures", paste0("fig34_contributions_", nm, ".png")), 2400, 1100, res = 200); plot(r$ct); dev.off() }
}
saveRDS(lapply(res, function(r) r[c("dec")]), file.path(out, "pooled_decompositions.rds"))
cat("\nDone. Overall decomposition by interval:\n"); print(rbindlist(lapply(names(res), function(nm) cbind(interval = nm, as.data.table(res[[nm]]$dec$overall)[, .(LH, LD, GH, GD, H, F, N, A, K, C, metacommunities, contrasts, combinations)]))))
