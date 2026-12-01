# Reproduce, descriptively, the published TREAM patterns (Haase et al. 2023, Nature 620:582): richness and abundance trends and the associations of site-level trends with the drivers.
# Simple per-site log-linear slopes and standardised least-squares fits (the paper used hierarchical Bayesian models); no significance tests. Run for all sites and for the sites not in Dataset 6.
suppressMessages(library(data.table)); B <- "/Users/graco-roza/Library/CloudStorage/OneDrive-UniversityofHelsinki/Admin/Academic-History/Post-graduation-UERJ/Doutorado/Capitulo IV/benchmark_data"; t7 <- file.path(B, "dataset7_tream_bagit/data"); out <- "dev/benchmarks/dataset7_tream/results"
sl <- fread(file.path(t7, "TREAM_siteLevel.csv")); sy <- fread(file.path(t7, "TREAM_siteYearLevel.csv"))
env6 <- fread(file.path(B, "dataset6_european_river_invertebrates/figshare-29820404/Environmental data per site and year.csv")); sl[, in_dataset6 := as.character(site_id) %in% unique(as.character(env6$site))]
slope <- function(d, v) { d <- d[get(v) > 0]; if (nrow(d) < 5) return(NA_real_); (exp(coef(lm(log(get(v)) ~ year, d))[2]) - 1) * 100 }
tr <- sy[, .(rich_slope = slope(.SD, "spp_richness"), abund_slope = slope(.SD, "abundance"), n_years = .N), by = site_id]
d <- merge(sl, tr, by = "site_id"); d[, independent := !in_dataset6]
summ <- rbindlist(lapply(list(all = d, independent_of_dataset6 = d[independent == TRUE]), function(x) data.table(sites = nrow(x), richness_pct_per_year = mean(x$rich_slope, na.rm = TRUE), richness_share_increasing = mean(x$rich_slope > 0, na.rm = TRUE), abundance_pct_per_year = mean(x$abund_slope, na.rm = TRUE), abundance_share_increasing = mean(x$abund_slope > 0, na.rm = TRUE))), idcol = "subset")
summ[, c("published_richness_pct", "published_richness_share", "published_abundance_pct", "published_abundance_share") := .(0.73, 0.70, 1.17, 0.61)]; print(summ); fwrite(summ, file.path(out, "published_trends_reproduction.csv"))
drv <- c(tmax_mean = "tmax_C_12moPrior", tmax_slope = "tmax_Est", ppt_mean = "ppt_mm_12moPrior", ppt_slope = "ppt_Est", dam = "dam_impact_score_lessthan100km", urban = "urban_meanPerc_upstr", crop = "crop_meanPerc_upstr")
pub <- data.table(driver = names(drv), richness_expected = c("positive", "negative", NA, "negative", "negative", "negative", "negative"), abundance_expected = c(NA, "negative", "negative", NA, "negative", NA, "negative"))
fit <- function(x, y) { z <- x[complete.cases(x[, c(y, unname(drv)), with = FALSE])]; X <- scale(as.matrix(z[, unname(drv), with = FALSE])); colnames(X) <- names(drv); b <- coef(lm(z[[y]] ~ X))[-1]; data.table(driver = names(drv), std_coef = unname(b), n = nrow(z)) }
rows <- list()
for (s in c("all", "independent_of_dataset6")) { x <- if (s == "all") d else d[independent == TRUE]; for (y in c("rich_slope", "abund_slope")) { f <- fit(x, y); f[, c("subset", "response") := .(s, y)]; rows[[length(rows) + 1]] <- f } }
res <- merge(rbindlist(rows), pub, by = "driver"); res[, expected := ifelse(response == "rich_slope", richness_expected, abundance_expected)]; res[, agrees := fifelse(is.na(expected), NA, (std_coef > 0) == (expected == "positive"))]
res <- res[, .(subset, response, driver, std_coef = round(std_coef, 4), expected, agrees, n)][order(subset, response)]; print(res); fwrite(res, file.path(out, "published_driver_associations_reproduction.csv"))
cat("\nAgreement with the published direction (only where the paper states one):\n"); print(res[!is.na(agrees), .(share_agree = mean(agrees), n_compared = .N), by = .(subset, response)])
