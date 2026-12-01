# Dataset 6, all pairs of years in one European model (lag as covariate); basins are the metacommunities; at most 150 site pairs per basin and pair of dates (the full set is far above 1e6 combinations); against the nulls (decomposition nulls only).
source("dev/benchmarks/common.R"); Sys.setenv(BENCH_DATA = Sys.getenv("BENCH_DATA"))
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
run_all_pairs("allpairs", comm, pred, sp, "lonlat", time = "year", metacommunity = "basin", formula = ~ ., budget = 150, B = 100, Bmodel = 0, cores = 4, out = out)