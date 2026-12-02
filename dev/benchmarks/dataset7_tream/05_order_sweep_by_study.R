# Zeta-order sweep for each TREAM study separately (each study is its own metacommunity run).
source("dev/benchmarks/common.R")
B <- "/Users/graco-roza/Library/CloudStorage/OneDrive-UniversityofHelsinki/Admin/Academic-History/Post-graduation-UERJ/Doutorado/Capitulo IV/benchmark_data"; t7 <- file.path(B, "dataset7_tream_bagit/data"); out <- "dev/benchmarks/dataset7_tream/results"; dir.create(file.path(out, "figures"), showWarnings = FALSE)
sl <- fread(file.path(t7, "TREAM_siteLevel.csv")); sy <- fread(file.path(t7, "TREAM_siteYearLevel.csv"))
in6 <- character()   # only needed for the "independent" subset, not used here (the Dataset 6 file is not required)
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

d <- prep("all")
dir.create(file.path(out, "by_study"), showWarnings = FALSE)
studies <- sort(unique(d$comm$study)); all <- list()
for (s in studies) {
  cm <- d$comm[d$comm$study == s, setdiff(names(d$comm), "study")]; cm <- cm[, c("site", "year", names(which(colSums(cm[, setdiff(names(cm), c("site", "year")), drop = FALSE]) > 0))), drop = FALSE]; sites <- unique(cm$site)
  if (length(sites) < 6) { cat("skip", s, "(", length(sites), "sites )\n"); next }
  pr <- d$pred[d$pred$site %in% sites, ]; sp <- d$sp[sites, , drop = FALSE]
  qs <- 2:min(4, length(sites) - 1)
  r <- tryCatch(order_sweep(s, cm, pr, sp, "lonlat", time = "year", metacommunity = NULL, qs = qs, budget = 150, B = 30L, cores = 2L, out = file.path(out, "by_study")), error = function(e) { message(s, ": ", conditionMessage(e)); NULL })
  if (!is.null(r)) { r$sites <- length(sites); r$years <- uniqueN(cm$year); all[[s]] <- r }
}
data.table::fwrite(data.table::rbindlist(all), file.path(out, "zeta_order_sweep_tream_by_study.csv"))
