# TREAM pooled models: combinations of sites only within a study (project unit; the descriptor says raw data are not comparable across projects), every study, pair of dates and combination weighted equally.
# Community: family-level incidence (common to all studies). Predictors: 12-month mean maximum temperature and precipitation, upstream crop and urban cover (site-year), dam impact, elevation and stream order (site level).
# Subsets: all (studies with >= 5 sites), independent (sites not in Dataset 6), no_denmark (sensitivity to the Danish genus/species switching). lambda = 0, in sample, no cross-validation.
suppressMessages({library(data.table); pkgload::load_all(".", quiet = TRUE)}); B <- "/Users/graco-roza/Library/CloudStorage/OneDrive-UniversityofHelsinki/Admin/Academic-History/Post-graduation-UERJ/Doutorado/Capitulo IV/benchmark_data"; t7 <- file.path(B, "dataset7_tream_bagit/data"); out <- "dev/benchmarks/dataset7_tream/results"; dir.create(file.path(out, "figures"), showWarnings = FALSE)
sl <- fread(file.path(t7, "TREAM_siteLevel.csv")); sy <- fread(file.path(t7, "TREAM_siteYearLevel.csv"))
env6 <- fread(file.path(B, "dataset6_european_river_invertebrates/figshare-29820404/Environmental data per site and year.csv")); in6 <- unique(as.character(env6$site))
sl[, site := as.character(site_id)]; sl <- sl[!site_id %in% c(100000309, 100000308)]                                   # duplicated locations named in the descriptor
sl <- sl[!is.na(dam_impact_score_lessthan100km) & !is.na(elevation_atPoint) & !is.na(strahler_streamOrder) & !is.na(Longitude_X)]
tx <- fread(file.path(t7, "TREAM_allTaxa.csv")); setnames(tx, "site_id", "site"); tx[, site := as.character(site)]; tx <- tx[abundance > 0 & site %in% sl$site]; tx[, fam := fifelse(Family %in% c("", NA), Group, Family)]
cm <- tx[, .(abundance = sum(abundance)), by = .(site, year, fam)]; W <- dcast(cm, site + year ~ fam, value.var = "abundance", fill = 0)
sy[, site := as.character(site_id)]; P <- merge(W[, .(site, year)], sy[, .(site, year, temperature = tmax_C_12moPrior, precipitation = ppt_mm_12moPrior, crop = crop_perc_upstr, urban = urban_perc_upstr)], by = c("site", "year"))
P <- merge(P, sl[, .(site, study = study_id, dam = dam_impact_score_lessthan100km, elevation = elevation_atPoint, stream_order = strahler_streamOrder, country = Country)], by = "site")
W <- merge(W, unique(P[, .(site, study)]), by = "site"); sp <- as.data.frame(unique(sl[, .(site, lon = Longitude_X, lat = Latitude_Y)])); rownames(sp) <- sp$site; sp$site <- NULL
prep <- function(sub) {
  keep <- unique(P$site); if (sub == "independent") keep <- setdiff(keep, in6); if (sub == "no_denmark") keep <- unique(P[!grepl("^Denmark", study) & site %in% keep, site])
  ns <- P[site %in% keep, .(n = uniqueN(site)), by = study]; ok <- ns[n >= 5, study]; keep <- unique(P[site %in% keep & study %in% ok, site])
  comm <- as.data.frame(W[site %in% keep]); pred <- as.data.frame(P[site %in% keep, .(site, year, temperature, precipitation, crop, urban, dam, elevation, stream_order)]); pred <- pred[!duplicated(pred[c("site", "year")]), ]
  list(comm = comm, pred = pred, sp = sp[keep, , drop = FALSE])
}
plan <- list(all = list(adjacent = "adjacent", annual = 1, five_year = 5, ten_year = 10), independent = list(adjacent = "adjacent", annual = 1, five_year = 5), no_denmark = list(annual = 1))
res <- list()
for (sub in names(plan)) { d <- prep(sub); cat("\n######", sub, "| communities:", nrow(d$comm), "| studies:", uniqueN(d$comm$study), "| sites:", uniqueN(d$comm$site), "| families:", ncol(d$comm) - 3, "\n")
  for (nm in names(plan[[sub]])) { tag <- paste(sub, nm, sep = "_")
    tr <- tryCatch(st_transitions(d$comm, d$pred, space = d$sp, time = "year", metacommunity = "study", interval = plan[[sub]][[nm]], q = 2, budget = 300, seed = 1), error = function(e) { message(tag, ": ", conditionMessage(e)); NULL }); if (is.null(tr)) next
    cat("\n=====", tag, "|", nrow(tr$a), "combinations,", length(unique(tr$rows$metacommunity)), "studies,", length(unique(tr$rows$period)), "contrasts\n"); dec <- st_decompose(tr)
    m <- tryCatch(suppressWarnings(st_change_model(~ ., tr)), error = function(e) { message(tag, " model: ", conditionMessage(e)); NULL }); r <- list(dec = dec, model = m)
    if (!is.null(m)) { r$resp <- tryCatch(st_response(m), error = function(e) NULL); r$ct <- tryCatch(st_contributions(m), error = function(e) NULL); print(m); if (!is.null(r$ct)) print(r$ct) }
    res[[tag]] <- r; w <- function(x, f) if (!is.null(x)) fwrite(x, file.path(out, paste0(f, "_", tag, ".csv")))
    w(dec$contrasts, "decomposition_contrasts"); w(dec$metacommunity, "decomposition_studies"); w(dec$overall, "decomposition_overall")
    if (!is.null(m)) { w(m$coefficients, "model_coefficients"); w(m$deviance, "deviance_explained"); w(m$derived, "derived_R2"); w(m$diagnostics, "model_diagnostics"); w(m$splines, "spline_parameters") }
    if (!is.null(r$resp)) { w(r$resp$curves, "response_curves"); w(r$resp$contrasts, "response_contrasts"); w(r$resp$status, "response_status") }
    if (!is.null(r$ct)) { w(r$ct$by_contrast, "contributions_contrast"); w(r$ct$by_metacommunity, "contributions_study"); w(r$ct$by_overall, "contributions_overall"); w(r$ct$compensation, "compensation"); w(r$ct$pairs, "compensation_pairs"); w(r$ct$diagnostics, "contribution_diagnostics") }
    if (sub == "all") { png(file.path(out, "figures", paste0("fig1_trajectory_", tag, ".png")), 1800, 700, res = 200); plot(dec); dev.off()
      if (!is.null(m)) { png(file.path(out, "figures", paste0("fig6_performance_", tag, ".png")), 1800, 700, res = 200); plot(m); dev.off() }
      if (!is.null(r$resp) && nrow(r$resp$curves)) { png(file.path(out, "figures", paste0("fig2_response_", tag, ".png")), 2400, 2400, res = 200); plot(r$resp); dev.off() }
      if (!is.null(r$ct)) { png(file.path(out, "figures", paste0("fig34_contributions_", tag, ".png")), 2400, 1300, res = 200); plot(r$ct); dev.off() } } } }
cat("\nOverall decomposition:\n"); print(rbindlist(lapply(names(res), function(t) cbind(run = t, as.data.table(res[[t]]$dec$overall)[, .(LH, LD, GH, GD, H, F, N, A, C, metacommunities, contrasts, combinations)]))))
