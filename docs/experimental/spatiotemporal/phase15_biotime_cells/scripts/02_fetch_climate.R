# Annual temperature and precipitation per cell-year at the cell centroid of the records (Open-Meteo ERA5 archive). Only public dataset coordinates and years are sent.
suppressMessages({library(data.table); library(jsonlite)}); D <- Sys.getenv("P15_DIR"); out <- "docs/experimental/spatiotemporal/phase15_biotime_cells/results/"
regs <- readRDS(file.path(D, "p15_regions.rds")); dir.create(file.path(D, "p15_climate"), showWarnings = FALSE); env <- list(); n <- 0
for (r in names(regs)) { x <- regs[[r]]; for (cl in rownames(x$coords)) { lat <- x$coords[cl, 1]; lon <- x$coords[cl, 2]; yrs <- sort(unique(x$records$time[x$records$site == cl])); if (x$realm == "Marine") next
  f <- file.path(D, "p15_climate", paste0(make.names(paste(r, cl)), ".json"))
  u <- sprintf("https://archive-api.open-meteo.com/v1/archive?latitude=%.3f&longitude=%.3f&start_date=%d-01-01&end_date=%d-12-31&daily=temperature_2m_mean,precipitation_sum&timezone=UTC", lat, lon, min(yrs), max(yrs))
  if (!file.exists(f) || file.size(f) < 200) { for (k in 1:5) { ok <- try(download.file(u, f, quiet = TRUE, method = "curl", extra = "-A research-client --max-time 120"), silent = TRUE); if (!inherits(ok, "try-error") && file.exists(f) && file.size(f) > 200 && !grepl("error", readChar(f, 60))) break; unlink(f); Sys.sleep(15 * k) }; Sys.sleep(1) }
  if (!file.exists(f)) { message("missing ", r, " ", cl); next }
  j <- tryCatch(fromJSON(f), error = function(e) NULL); if (is.null(j) || is.null(j$daily)) next
  d <- data.table(date = as.Date(j$daily$time), t = j$daily$temperature_2m_mean, p = j$daily$precipitation_sum); d[, year := as.integer(format(date, "%Y"))]
  a <- d[, .(temperature = mean(t, na.rm = TRUE), precipitation = sum(p, na.rm = TRUE), days = sum(is.finite(t))), year][days >= 360]
  env[[paste(r, cl)]] <- data.table(regional_level = r, site = cl, a[, .(year, temperature, precipitation)]); n <- n + 1; if (n %% 50 == 0) cat(n, "cells\n") } }
env <- rbindlist(env); fwrite(env, paste0(out, "climate_cell_year.csv")); cat("cells with climate:", uniqueN(env[, .(regional_level, site)]), "\n")
