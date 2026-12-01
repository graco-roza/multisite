# Reproduce the published multiple-site Bray-Curtis (tax_bray, per basin and year) from the TREAM community, at three candidate taxonomic resolutions.
# The paper does not state how taxa were harmonised and the repository has no preparation code, so the resolution that reproduces Data 1 best is chosen and documented.
suppressMessages({library(data.table); library(betapart)})
B <- Sys.getenv("BENCH_DATA"); f6 <- file.path(B, "dataset6_european_river_invertebrates/figshare-29820404"); t7 <- file.path(B, "dataset7_tream_bagit/data"); out <- "dev/benchmarks/dataset6_european_rivers/results"
env <- fread(file.path(f6, "Environmental data per site and year.csv")); env[, site := as.character(site)]
bb <- fread(file.path(f6, "Beta diversity by basin and year.csv")); cov <- fread(file.path(out, "basin_coverage.csv")); complete <- cov[complete == TRUE, basin]
tx <- fread(file.path(t7, "TREAM_allTaxa.csv")); setnames(tx, c("site_id", "Genus/group"), c("site", "genus")); tx[, site := as.character(site)]; tx <- tx[abundance > 0]
tx[, gen := fifelse(genus %in% c("", NA), Family, sub(" .*", "", genus))]; tx[, fam := fifelse(Family %in% c("", NA), Group, Family)]
key <- unique(env[basin %in% complete, .(basin, site, year)])
levels <- c(taxon_id = "taxon_id", genus = "gen", family = "fam")
res <- rbindlist(lapply(names(levels), function(lv) {
  d <- merge(key, tx[, .(site, year, taxon = get(levels[[lv]]), abundance)], by = c("site", "year"))[, .(abundance = sum(abundance)), by = .(basin, year, site, taxon)]
  d[, { m <- dcast(.SD, site ~ taxon, value.var = "abundance", fill = 0); x <- as.matrix(m[, -1]); .(beta = tryCatch(beta.multi.abund(x, index.family = "bray")$beta.BRAY, error = function(e) NA_real_), n_sites = nrow(x), n_taxa = ncol(x)) }, by = .(basin, year)][, level := lv]
}))
m <- merge(res, bb[, .(basin, year, published = tax_bray)], by = c("basin", "year"))
fwrite(m, file.path(out, "beta_reproduction_by_basin_year.csv"))
s <- m[, .(n = .N, cor = round(cor(beta, published, use = "complete"), 3), mean_abs_diff = round(mean(abs(beta - published), na.rm = TRUE), 3), mean_diff = round(mean(beta - published, na.rm = TRUE), 3)), by = level]; print(s); fwrite(s, file.path(out, "beta_reproduction_summary.csv"))
sl <- m[, { f <- lm(beta ~ I(year - mean(year))); g <- lm(published ~ I(year - mean(year))); .(slope_reproduced = coef(f)[2], slope_published = coef(g)[2]) }, by = .(basin, level)]
s2 <- sl[, .(n_basins = .N, cor_of_basin_slopes = round(cor(slope_reproduced, slope_published), 3), same_sign = round(mean(sign(slope_reproduced) == sign(slope_published)), 3)), by = level]; print(s2); fwrite(sl, file.path(out, "beta_slopes_by_basin.csv"))
