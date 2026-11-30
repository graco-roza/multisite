# Extract annual environment at each cell centre from the four global 0.25 degree rasters (23 bands, y2001..y2023) exported from Google Earth Engine.
suppressMessages({library(data.table); library(stars); library(sf)}); S <- Sys.getenv("P16_DIR"); sfx <- Sys.getenv("P16_SUFFIX", ""); out <- "docs/experimental/spatiotemporal/phase16_biotime_all/results/"
regs <- readRDS(file.path(S, paste0("p16_regions", sfx, ".rds")))
cells <- rbindlist(lapply(names(regs), function(r) { x <- regs[[r]]; data.table(regional_level = r, site = rownames(x$coords), lat = x$coords[, 1], lon = x$coords[, 2]) }))
pts <- st_as_sf(cells, coords = c("lon", "lat"), crs = 4326, remove = FALSE); res <- list()
for (v in c("temperature", "precipitation", "woody", "human")) { f <- file.path(S, "rasters", paste0("p16_", v, "_025deg.tif")); stopifnot(file.exists(f)); r <- read_stars(f); val <- st_extract(r, pts)
  a <- val[[1]]; if (nrow(a) != nrow(pts)) a <- t(a)
  d <- data.table(cells[, .(regional_level, site)], a); setnames(d, c("regional_level", "site", 2001:2023)); res[[v]] <- melt(d, id.vars = c("regional_level", "site"), variable.name = "year", value.name = v) }
env <- Reduce(function(a, b) merge(a, b, by = c("regional_level", "site", "year")), res); env[, year := as.integer(as.character(year))]

# Fill missing temperature (open sea: ERA5-Land has no value) with annual mean HadISST sea-surface temperature at the nearest ocean cell within 3 degrees; the source is recorded per cell-year.
suppressMessages(library(ncdf4)); h <- nc_open(file.path(Sys.getenv("ST11_DIR"), "hadisst", "HadISST_sst.nc")); hlon <- ncvar_get(h, "longitude"); hlat <- ncvar_get(h, "latitude"); tm <- as.Date("1870-01-01") + ncvar_get(h, "time"); hy <- as.integer(format(tm, "%Y")); sel <- which(hy >= 2001 & hy <= 2023)
sst <- ncvar_get(h, "sst", start = c(1, 1, min(sel)), count = c(-1, -1, length(sel))); nc_close(h); sst[sst < -100] <- NA; yy <- hy[sel]; A <- array(NA_real_, c(dim(sst)[1:2], 23)); for (k in 1:23) { i <- which(yy == 2000 + k); if (length(i) == 12) A[, , k] <- apply(sst[, , i, drop = FALSE], c(1, 2), mean) }
env[, temp_source := fifelse(is.na(temperature), "pending", "ERA5-Land")]; need <- unique(env[is.na(temperature), .(regional_level, site)]); need <- merge(need, cells, by = c("regional_level", "site"))
for (i in seq_len(nrow(need))) { ci <- which.min(abs(hlon - need$lon[i])); cj <- which.min(abs(hlat - need$lat[i])); v <- NULL
  for (r in 0:3) { g <- expand.grid(di = -r:r, dj = -r:r); g <- g[pmax(abs(g$di), abs(g$dj)) == r, ]; for (z in seq_len(nrow(g))) { a <- ci + g$di[z]; b <- cj + g$dj[z]; if (a < 1) a <- a + length(hlon); if (a > length(hlon)) a <- a - length(hlon); if (b < 1 || b > length(hlat)) next; w <- A[a, b, ]; if (mean(is.finite(w)) > .8) { v <- w; break } }; if (!is.null(v)) break }
  if (!is.null(v)) { ix <- env[, which(regional_level == need$regional_level[i] & site == need$site[i] & is.na(temperature))]; yrs <- env$year[ix] - 2000; env[ix, `:=`(temperature = v[yrs], temp_source = "HadISST")] } }
env[temp_source == "pending", temp_source := "none"]; cat("temperature source share:", paste(names(table(env$temp_source)), round(prop.table(table(env$temp_source)), 3), collapse = "; "), "\n")
fwrite(env, paste0(out, "environment_cell_year", sfx, ".csv")); cat("cells:", nrow(cells), " cell-years:", nrow(env), " share NA temperature:", round(mean(is.na(env$temperature)), 3), " woody NA:", round(mean(is.na(env$woody)), 3), "\n")
