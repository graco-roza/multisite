# Dataset A temperature. DATRAS haul records carry no temperature for this survey (SurTemp and BotTemp are -9 in every haul), and the
# original ICES oceanographic surface-temperature series (depth < 10 m, first quarter) is not reachable from DATRAS. DECLARED SUBSTITUTE:
# Met Office HadISST v1.1 monthly SST (1 degree), mean of January-March, in the 1-degree cell containing each rectangle centre
# (nearest ocean cell if that cell is masked as land/ice). The download is large and stays outside the repository.
suppressMessages(library(ncdf4))
raw <- Sys.getenv("ST11_DIR"); dir.create(file.path(raw, "hadisst"), showWarnings = FALSE)
gz <- file.path(raw, "hadisst", "HadISST_sst.nc.gz"); nc <- sub("\\.gz$", "", gz); u <- "https://www.metoffice.gov.uk/hadobs/hadisst/data/HadISST_sst.nc.gz"
if (!file.exists(gz)) download.file(u, gz, mode = "wb", method = "curl", extra = "--max-time 900 -A Mozilla/5.0")
if (!file.exists(nc)) system2("gunzip", c("-k", shQuote(gz)))
pan <- readRDS(file.path(raw, "A_panel_hauls.rds")); rc <- unique(pan$hauls[, c("StatRec", "rect_lat", "rect_lon")])
f <- nc_open(nc); lon <- ncvar_get(f, "longitude"); lat <- ncvar_get(f, "latitude")
tm <- as.Date("1870-01-01") + ncvar_get(f, "time"); yr <- as.integer(format(tm, "%Y")); mo <- as.integer(format(tm, "%m"))
sel <- which(yr >= 1985 & yr <= 2013 & mo <= 3); out <- list()
for (i in seq_len(nrow(rc))) {
  ci <- order(abs(lon - rc$rect_lon[i]) + 0 * lon)[1]; cj <- order(abs(lat - rc$rect_lat[i]))[1]
  cand <- expand.grid(di = -1:1, dj = -1:1); cand$d <- abs(cand$di) + abs(cand$dj); cand <- cand[order(cand$d), ]; used <- NA
  for (k in seq_len(nrow(cand))) {
    v <- ncvar_get(f, "sst", start = c(ci + cand$di[k], cj + cand$dj[k], min(sel)), count = c(1, 1, max(sel) - min(sel) + 1))
    v[v < -100] <- NA; if (mean(is.finite(v[sel - min(sel) + 1])) > 0.9) { used <- sprintf("%.1f,%.1f", lat[cj + cand$dj[k]], lon[ci + cand$di[k]]); break } }
  s <- v[sel - min(sel) + 1]
  out[[i]] <- data.frame(StatRec = rc$StatRec[i], year = sort(unique(yr[sel])), sst_q1 = as.vector(tapply(s, yr[sel], mean, na.rm = TRUE)), cell = used)
}
nc_close(f); sst <- do.call(rbind, out); saveRDS(sst, file.path(raw, "A_sst.rds"))
write.csv(sst[, c("StatRec", "year", "sst_q1")], "phase11_empirical_benchmarks/results/A_sst_rectangle_year.csv", row.names = FALSE)
write.csv(data.frame(file = "HadISST_sst.nc.gz", url = u, bytes = file.size(gz), md5 = unname(tools::md5sum(gz)), accessed = format(Sys.Date())), "phase11_empirical_benchmarks/data_manifest/A_sst_manifest.csv", row.names = FALSE)
cat("rect-years:", nrow(sst), " missing:", sum(!is.finite(sst$sst_q1)), " cells unresolved:", sum(is.na(sst$cell)), "\n"); print(round(tapply(sst$sst_q1, sst$year, mean, na.rm = TRUE), 2))
