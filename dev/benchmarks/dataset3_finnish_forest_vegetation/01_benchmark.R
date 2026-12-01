# Dataset 3 (Kaarlejarvi et al. 2021): boreal forest understorey resurveyed 1985, 1995, 2006. Subset A = no management between surveys; subset B = managed 1985-1995.
# (1) reproduce the within-site temporal turnover patterns; (2) exact decomposition of the change in spatial dissimilarity (undisturbed forests; fertility x age groups; managed sites by disturbance type);
# (3) environmental model for the undisturbed forests. lambda = 0, in sample, no cross-validation, no tests.
suppressMessages({library(data.table); pkgload::load_all(".", quiet = TRUE)}); B <- "/Users/graco-roza/Library/CloudStorage/OneDrive-UniversityofHelsinki/Admin/Academic-History/Post-graduation-UERJ/Doutorado/Capitulo IV/benchmark_data"; f <- file.path(B, "dataset3_finnish_forest_vegetation/raw"); out <- "dev/benchmarks/dataset3_finnish_forest_vegetation/results"
A <- fread(file.path(f, "subsetA.csv")); Bd <- fread(file.path(f, "subsetB.csv"))
metaA <- c("Site_year_pair", "Sampling_period", "Type_year", "Year", "Site", "CN_2006", "Cluster", "Bioclim_zone", "Time_since_disturbance", "ave_GDD5_preceding_10y", "richness", "pool"); spA <- setdiff(names(A), metaA)
metaB <- c("Site_year_pair", "Sampling_period", "Disturbance_type", "years_since", "Type_year", "Year", "Site", "CN_2006", "Cluster", "Bioclim_zone", "ave_GDD5_preceding_10y", "richness", "pool"); spB <- setdiff(names(Bd), metaB)
# ---- (1) within-site temporal turnover (published analysis, descriptive) ----
turn <- function(d, sp) { X <- as.matrix(d[, ..sp]); id <- d$Site_year_pair; ty <- d$Type_year; rbindlist(lapply(unique(id), function(p) { a <- X[id == p & ty == "Start_year", ]; b <- X[id == p & ty == "End_year", ]; s <- d[id == p & ty == "Start_year"]
  pa <- a / sum(a); pb <- b / sum(b); data.table(pair = p, period = s$Sampling_period, site = s$Site, tsd = s$Time_since_disturbance, cn = s$CN_2006, zone = s$Bioclim_zone, gains = sum(a == 0 & b > 0), losses = sum(a > 0 & b == 0), richness_change = sum(b > 0) - sum(a > 0),
  richness_turnover = (sum(a == 0 & b > 0) + sum(a > 0 & b == 0)) / sum(a > 0 | b > 0), abundance_turnover = sum(abs(pa - pb)) / 2) })) }
tA <- turn(A, spA); tA[, age := cut(tsd, c(0, 20, 100, 140, Inf), labels = c("recent (1-20 y)", "31-100 y", "101-140 y", "over 140 y"))]
cat("within-site turnover pairs:", nrow(tA), "| with C:N:", sum(!is.na(tA$cn)), "\n"); sm <- tA[, .(pairs = .N, richness_turnover = mean(richness_turnover), abundance_turnover = mean(abundance_turnover), gains = mean(gains), losses = mean(losses), richness_change = mean(richness_change)), by = age][order(age)]; print(sm)
sl <- function(d, y) if (sum(!is.na(d$cn)) >= 10) coef(lm(d[[y]] ~ d$cn))[2] else NA_real_
slp <- tA[!is.na(cn), .(pairs = .N, slope_abundance_turnover = sl(.SD, "abundance_turnover"), slope_losses = sl(.SD, "losses"), slope_gains = sl(.SD, "gains"), slope_richness_turnover = sl(.SD, "richness_turnover"), slope_richness_change = sl(.SD, "richness_change")), by = age][order(age)]; print(slp)
fwrite(sm, file.path(out, "published_turnover_by_age_reproduction.csv")); fwrite(slp, file.path(out, "published_turnover_cn_slopes_reproduction.csv"))
# ---- site-year tables ----
mk <- function(d, sp, grp = NULL) { d <- d[!duplicated(d[, .(Site, Year)])]; comm <- data.frame(site = as.character(d$Site), time = d$Year, as.data.frame(d[, ..sp]), check.names = FALSE)
  pred <- data.frame(site = as.character(d$Site), time = d$Year, GDD5 = d$ave_GDD5_preceding_10y, CN = d$CN_2006, zone = d$Bioclim_zone, TSD = if ("Time_since_disturbance" %in% names(d)) d$Time_since_disturbance else NA_real_); list(comm = comm, pred = pred, d = d) }
cat("site-years that appear in two pairs with different time-since-disturbance values:", sum(A[, uniqueN(Time_since_disturbance), by = .(Site, Year)]$V1 > 1), "of", sum(duplicated(A[, .(Site, Year)])), "duplicated site-years (the first value is used)\n")
a <- mk(A, spA)
cnS <- unique(A[!is.na(CN_2006), .(Site = as.character(Site), cn = CN_2006)]); a$pred$CN <- cnS$cn[match(a$pred$site, cnS$Site)]
# ---- (2) decomposition ----
run <- function(comm, pred, grp, label, budget = 400, interval = "adjacent") { tr <- tryCatch(st_transitions(comm, pred, metacommunity = grp, interval = interval, q = 2, budget = budget, seed = 1), error = function(e) { message(label, ": ", conditionMessage(e)); NULL }); if (is.null(tr)) return(NULL); list(tr = tr, dec = st_decompose(tr)) }
all <- run(a$comm, a$pred[, c("site", "time", "GDD5", "TSD", "zone")], NULL, "A all"); cat("\nUNDISTURBED (subset A), all sites\n"); print(all$dec$contrasts[, c("initial", "final", "lag", "H", "F", "N", "A", "C", "combinations")])
site_cls <- a$pred[order(a$pred$site, a$pred$time), c("site", "CN", "TSD")]; site_cls <- site_cls[!duplicated(site_cls$site), ];   # time since disturbance at the first survey of each site
  med <- median(site_cls$CN, na.rm = TRUE); cat("median C:N among sites with C:N:", round(med, 1), "\n")
site_cls$fert <- ifelse(is.na(site_cls$CN), NA, ifelse(site_cls$CN <= med, "fertile", "poor")); site_cls$age <- as.character(cut(site_cls$TSD, c(0, 20, 100, Inf), labels = c("recent", "middle", "old")))
site_cls$grp <- ifelse(is.na(site_cls$fert), NA, paste(site_cls$fert, site_cls$age, sep = " | ")); gl <- setNames(site_cls$grp, site_cls$site); keep <- !is.na(gl); cat("sites per fertility x age group:\n"); print(table(gl))
cm <- a$comm[a$comm$site %in% names(gl)[keep], ]; pr <- a$pred[a$pred$site %in% names(gl)[keep], c("site", "time", "GDD5", "TSD", "zone")]; big <- names(which(table(gl[keep]) >= 8))
gres <- run(cm[gl[cm$site] %in% big, ], pr[gl[pr$site] %in% big, ], gl[keep][gl[keep] %in% big], "groups"); cat("\nBY FERTILITY x AGE (metacommunities with at least 8 sites)\n"); print(gres$dec$metacommunity[, c("metacommunity", "H", "F", "N", "A", "C", "contrasts", "combinations")])
# managed sites
b <- mk(Bd, spB); b$pred$CN <- Bd[Type_year == "Start_year"]$CN_2006[match(b$pred$site, as.character(Bd[Type_year == "Start_year"]$Site))]
bt <- setNames(Bd[Type_year == "Start_year"]$Disturbance_type, as.character(Bd[Type_year == "Start_year"]$Site)); bres <- run(b$comm, b$pred[, c("site", "time", "GDD5", "zone")], bt, "B types"); cat("\nMANAGED 1985-1995 BY DISTURBANCE TYPE\n"); print(bres$dec$metacommunity[, c("metacommunity", "H", "F", "N", "A", "C", "combinations")])
bcn <- Bd[Type_year == "Start_year", .(Site = as.character(Site), fert = ifelse(CN_2006 <= median(CN_2006, na.rm = TRUE), "fertile", "poor"))]; bf <- setNames(bcn$fert, bcn$Site); bfres <- run(b$comm, b$pred[, c("site", "time", "GDD5", "zone")], bf, "B fertility"); cat("\nMANAGED BY FERTILITY\n"); print(bfres$dec$metacommunity[, c("metacommunity", "H", "F", "N", "A", "C", "combinations")])
w <- function(x, nm) if (!is.null(x)) fwrite(x, file.path(out, paste0(nm, ".csv")))
w(all$dec$contrasts, "decomposition_contrasts_undisturbed"); w(all$dec$metacommunity, "decomposition_overall_undisturbed"); w(gres$dec$metacommunity, "decomposition_by_fertility_age"); w(bres$dec$metacommunity, "decomposition_managed_by_type"); w(bfres$dec$metacommunity, "decomposition_managed_by_fertility")
# ---- (3) environmental model, undisturbed forests ----
mdl <- function(pred, form, nm) { tr <- st_transitions(a$comm[a$comm$site %in% pred$site, ], pred, interval = "adjacent", q = 2, budget = 1500, seed = 1); m <- suppressWarnings(st_change_model(form, tr)); cat("\n=====", nm, "|", nrow(tr$a), "combinations\n"); print(m); print(m$diagnostics[m$diagnostics$model == "full", c("component", "n_rows", "n_columns_fitted", "converged", "saturated", "low_df")])
  r <- tryCatch(st_response(m), error = function(e) NULL); ct <- tryCatch(st_contributions(m), error = function(e) NULL); if (!is.null(ct)) print(ct); list(m = m, r = r, ct = ct, tr = tr) }
m1 <- mdl(a$pred[, c("site", "time", "GDD5", "TSD", "zone")], ~ GDD5 + TSD + zone, "M1 all undisturbed sites: GDD5 + time since disturbance + zone")
m2 <- mdl(a$pred[!is.na(a$pred$CN), c("site", "time", "GDD5", "TSD", "CN", "zone")], ~ GDD5 + TSD + CN + zone, "M2 sites with C:N: + fertility")
for (nm in c("m1", "m2")) { x <- get(nm); w(x$m$coefficients, paste0("model_coefficients_", nm)); w(x$m$deviance, paste0("deviance_explained_", nm)); w(x$m$derived, paste0("derived_R2_", nm)); w(x$m$diagnostics, paste0("model_diagnostics_", nm)); if (!is.null(x$r)) { w(x$r$curves, paste0("response_curves_", nm)); w(x$r$contrasts, paste0("response_contrasts_", nm)); w(x$r$status, paste0("response_status_", nm)) }
  if (!is.null(x$ct)) { w(x$ct$by_contrast, paste0("contributions_contrast_", nm)); w(x$ct$by_metacommunity, paste0("contributions_overall_", nm)); w(x$ct$compensation, paste0("compensation_", nm)); w(x$ct$pairs, paste0("compensation_pairs_", nm)) } }
fg <- file.path(out, "figures"); png(file.path(fg, "fig1_trajectory_undisturbed.png"), 1800, 700, res = 200); plot(all$dec); dev.off(); png(file.path(fg, "fig6_performance_m1.png"), 1800, 700, res = 200); plot(m1$m); dev.off()
if (!is.null(m1$r) && nrow(m1$r$curves)) { png(file.path(fg, "fig2_response_m1.png"), 2200, 1400, res = 200); plot(m1$r); dev.off() }; if (!is.null(m1$ct)) { png(file.path(fg, "fig34_contributions_m1.png"), 2200, 1000, res = 200); plot(m1$ct); dev.off() }; cat("\nDONE\n")
