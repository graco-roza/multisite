# Dataset 6 (Cortes-Guzman et al. 2026, Glob Change Biol 32(1):e70716, doi:10.1111/gcb.70716; data doi:10.6084/m9.figshare.29820404).
# The figshare files hold derived indices only. The community matrix has to come from TREAM (doi:10.5063/F1NG4P4R). This script links them and reports coverage.
# Data are kept outside the repository: set BENCH_DATA to the folder that holds dataset6_european_river_invertebrates/ and dataset7_tream_bagit/.
suppressMessages(library(data.table))
B <- Sys.getenv("BENCH_DATA"); f6 <- file.path(B, "dataset6_european_river_invertebrates/figshare-29820404"); t7 <- file.path(B, "dataset7_tream_bagit/data")
out <- file.path("dev/benchmarks/dataset6_european_rivers/results")
env <- fread(file.path(f6, "Environmental data per site and year.csv")); env[, site := as.character(site)]
tx <- fread(file.path(t7, "TREAM_allTaxa.csv"), select = c("site_id", "year")); tx[, site := as.character(site_id)]
sy <- unique(env[, .(basin, site, country, year)]); has <- unique(tx[, .(site, year)])[, in_tream := TRUE]
sy <- merge(sy, has, by = c("site", "year"), all.x = TRUE); sy[is.na(in_tream), in_tream := FALSE]
site_cov <- sy[, .(site_years = .N, with_community = sum(in_tream)), by = .(basin, country, site)]
basin <- site_cov[, .(country = country[1], sites = .N, sites_in_tream = sum(with_community > 0), site_years = sum(site_years), site_years_with_community = sum(with_community)), by = basin]
basin[, complete := sites == sites_in_tream & site_years == site_years_with_community]
fwrite(basin[order(basin)], file.path(out, "basin_coverage.csv")); fwrite(site_cov, file.path(out, "site_coverage.csv"))
cat("basins:", nrow(basin), "| complete in TREAM:", sum(basin$complete), "| partial:", sum(!basin$complete & basin$sites_in_tream > 0), "| none:", sum(basin$sites_in_tream == 0), "\n")
print(basin[order(-complete, country)][, .(basin, country, sites, sites_in_tream, site_years, site_years_with_community, complete)], nrows = 60)
