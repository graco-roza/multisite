# Dataset 3, all pairs of surveys (1985, 1995, 2006) in one model, all site pairs, against the nulls.
source("dev/benchmarks/common.R"); B <- "/Users/graco-roza/Library/CloudStorage/OneDrive-UniversityofHelsinki/Admin/Academic-History/Post-graduation-UERJ/Doutorado/Capitulo IV/benchmark_data"; f <- file.path(B, "dataset3_finnish_forest_vegetation/raw"); out <- "dev/benchmarks/dataset3_finnish_forest_vegetation/results"
A <- fread(file.path(f, "subsetA.csv")); Bd <- fread(file.path(f, "subsetB.csv"))
metaA <- c("Site_year_pair", "Sampling_period", "Type_year", "Year", "Site", "CN_2006", "Cluster", "Bioclim_zone", "Time_since_disturbance", "ave_GDD5_preceding_10y", "richness", "pool"); spA <- setdiff(names(A), metaA)
metaB <- c("Site_year_pair", "Sampling_period", "Disturbance_type", "years_since", "Type_year", "Year", "Site", "CN_2006", "Cluster", "Bioclim_zone", "ave_GDD5_preceding_10y", "richness", "pool"); spB <- setdiff(names(Bd), metaB)
mk <- function(d, sp, grp = NULL) { d <- d[!duplicated(d[, .(Site, Year)])]; comm <- data.frame(site = as.character(d$Site), time = d$Year, as.data.frame(d[, ..sp]), check.names = FALSE)
  pred <- data.frame(site = as.character(d$Site), time = d$Year, GDD5 = d$ave_GDD5_preceding_10y, CN = d$CN_2006, zone = d$Bioclim_zone, TSD = if ("Time_since_disturbance" %in% names(d)) d$Time_since_disturbance else NA_real_); list(comm = comm, pred = pred, d = d) }
cat("site-years that appear in two pairs with different time-since-disturbance values:", sum(A[, uniqueN(Time_since_disturbance), by = .(Site, Year)]$V1 > 1), "of", sum(duplicated(A[, .(Site, Year)])), "duplicated site-years (the first value is used)\n")
a <- mk(A, spA)
cnS <- unique(A[!is.na(CN_2006), .(Site = as.character(Site), cn = CN_2006)]); a$pred$CN <- cnS$cn[match(a$pred$site, cnS$Site)]
o <- "dev/benchmarks/dataset3_finnish_forest_vegetation/results"
p1 <- a$pred[, c("site", "time", "GDD5", "TSD", "zone")]
r1 <- run_all_pairs("allpairs_M1", a$comm, p1, NULL, time = "time", formula = ~ GDD5 + TSD + zone, B = 100, Bmodel = 20, cores = 4, out = o)
k <- !is.na(a$pred$CN); p2 <- a$pred[k, c("site", "time", "GDD5", "TSD", "CN", "zone")]
r2 <- run_all_pairs("allpairs_M2", a$comm[a$comm$site %in% p2$site, ], p2, NULL, time = "time", formula = ~ GDD5 + TSD + CN + zone, B = 100, Bmodel = 20, cores = 4, out = o)
