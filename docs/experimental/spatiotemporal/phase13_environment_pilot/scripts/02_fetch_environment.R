# Annual environment per region and year. Terrestrial and freshwater regions: annual mean air temperature and annual precipitation at the region centroid
# from the Open-Meteo historical archive (ERA5-based; free, no key; only public dataset coordinates and dates are sent). Marine regions: annual mean sea-surface
# temperature from HadISST (1 degree) at the nearest ocean cell (file downloaded in Phase XI). Raw responses stay outside the repository.
suppressMessages({library(data.table); library(jsonlite)}); D <- Sys.getenv("ST12_DIR"); out <- "docs/experimental/spatiotemporal/phase13_environment_pilot/results/"
regs <- readRDS(file.path(D, "p13_regions.rds")); dir.create(file.path(D, "p13_climate"), showWarnings = FALSE); env <- list(); man <- list()
for (r in names(regs)) { x <- regs[[r]]; yrs <- x$years; lat <- x$centroid[1]; lon <- x$centroid[2]
  if (x$realm == "Marine") next
  f <- file.path(D, "p13_climate", paste0(make.names(r), ".json"))
  u <- sprintf("https://archive-api.open-meteo.com/v1/archive?latitude=%.4f&longitude=%.4f&start_date=%d-01-01&end_date=%d-12-31&daily=temperature_2m_mean,precipitation_sum&timezone=UTC", lat, lon, min(yrs), max(yrs))
  if (!file.exists(f)) { for (k in 1:4) { ok <- try(download.file(u, f, quiet = TRUE, method = "curl", extra = "-A research-client --max-time 120"), silent = TRUE); if (!inherits(ok, "try-error") && file.exists(f) && file.size(f) > 200) break; Sys.sleep(20 * k) }; Sys.sleep(2) }
  j <- tryCatch(fromJSON(f), error = function(e) NULL); if (is.null(j) || is.null(j$daily)) { message("no data for ", r); next }
  d <- data.table(date = as.Date(j$daily$time), t = j$daily$temperature_2m_mean, p = j$daily$precipitation_sum); d[, year := as.integer(format(date, "%Y"))]
  a <- d[, .(temperature = mean(t, na.rm = TRUE), precipitation = sum(p, na.rm = TRUE), days = sum(is.finite(t))), year][days >= 360]
  env[[r]] <- data.table(regional_level = r, a[, .(year, temperature, precipitation)], source = "Open-Meteo ERA5 archive, centroid"); man[[r]] <- data.table(regional_level = r, lat = round(lat, 4), lon = round(lon, 4), bytes = file.size(f), md5 = unname(tools::md5sum(f)), accessed = format(Sys.Date())) }
# marine: HadISST annual mean SST
suppressMessages(library(ncdf4)); nc <- file.path(Sys.getenv("ST11_DIR"), "hadisst", "HadISST_sst.nc"); stopifnot(file.exists(nc)); h <- nc_open(nc); lon <- ncvar_get(h, "longitude"); lat <- ncvar_get(h, "latitude")
tm <- as.Date("1870-01-01") + ncvar_get(h, "time"); yr <- as.integer(format(tm, "%Y"))
for (r in names(regs)[vapply(regs, function(x) x$realm == "Marine", NA)]) { x <- regs[[r]]; ci <- which.min(abs(lon - x$centroid[2])); cj <- which.min(abs(lat - x$centroid[1])); used <- NULL
  cand <- expand.grid(di = -2:2, dj = -2:2); cand$d <- abs(cand$di) + abs(cand$dj); cand <- cand[order(cand$d), ]; sel <- which(yr >= min(x$years) & yr <= max(x$years))
  for (k in seq_len(nrow(cand))) { v <- ncvar_get(h, "sst", start = c(ci + cand$di[k], cj + cand$dj[k], min(sel)), count = c(1, 1, length(sel))); v[v < -100] <- NA; if (mean(is.finite(v)) > .9) { used <- c(lat[cj + cand$dj[k]], lon[ci + cand$di[k]]); break } }
  if (is.null(used)) { message("no ocean cell for ", r); next }
  env[[r]] <- data.table(regional_level = r, year = as.integer(names(tapply(v, yr[sel], mean, na.rm = TRUE))), temperature = as.vector(tapply(v, yr[sel], mean, na.rm = TRUE)), precipitation = NA_real_, source = sprintf("HadISST cell %.1f,%.1f", used[1], used[2])) }
nc_close(h); env <- rbindlist(env); fwrite(env, paste0(out, "environment_annual.csv")); fwrite(rbindlist(man), "docs/experimental/spatiotemporal/phase13_environment_pilot/results/environment_requests.csv")
cat("regions with environment:", uniqueN(env$regional_level), "of", length(regs), "\n"); print(env[, .(years = .N, t_mean = mean(temperature), t_slope_per_decade = 10 * coef(lm(temperature ~ year))[2]), regional_level][1:10])
