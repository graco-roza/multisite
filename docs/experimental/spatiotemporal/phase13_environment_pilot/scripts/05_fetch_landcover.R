# MODIS MCD12Q1 land cover (IGBP) around each non-marine region centroid, 2001-2022, from the ORNL DAAC subset service. Only public dataset coordinates are sent.
suppressMessages({library(data.table); library(jsonlite)}); D <- Sys.getenv("ST12_DIR"); out <- "docs/experimental/spatiotemporal/phase13_environment_pilot/results/"
regs <- readRDS(file.path(D, "p13_regions.rds")); feas <- fread("docs/experimental/spatiotemporal/phase12_blowes_benchmark/results/environment_feasibility.csv")[, .(regional_level, extent_km)]
dir.create(file.path(D, "p13_landcover"), showWarnings = FALSE); res <- list(); man <- list()
woody <- c(1, 2, 3, 4, 5, 8, 9); human <- c(12, 13, 14)
for (r in names(regs)) { x <- regs[[r]]; if (x$realm == "Marine") next; lat <- x$centroid[1]; lon <- x$centroid[2]; yrs <- intersect(x$years, 2001:2022); if (length(yrs) < 8) next
  f <- file.path(D, "p13_landcover", paste0(make.names(r), ".rds")); got <- list()
  if (file.exists(f)) got <- readRDS(f) else { for (ch in split(2001:2022, ceiling(seq_along(2001:2022) / 8))) {
      u <- sprintf("https://modis.ornl.gov/rst/api/v1/MCD12Q1/subset?latitude=%.4f&longitude=%.4f&startDate=A%d001&endDate=A%d001&kmAboveBelow=2&kmLeftRight=2&band=LC_Type1", lat, lon, min(ch), max(ch))
      j <- NULL; for (k in 1:4) { j <- tryCatch(fromJSON(u, simplifyVector = FALSE), error = function(e) NULL); if (!is.null(j$subset)) break; Sys.sleep(5 * k) }
      if (is.null(j$subset)) { message("failed ", r, " ", min(ch)); next }; for (s in j$subset) got[[as.character(as.integer(substr(s$calendar_date, 1, 4)))]] <- unlist(s$data); Sys.sleep(1.5) }; saveRDS(got, f) }
  if (!length(got)) next
  d <- rbindlist(lapply(names(got), function(y) { v <- got[[y]]; v <- v[v <= 17]; data.table(regional_level = r, year = as.integer(y), woody = mean(v %in% woody), human = mean(v %in% human), pixels = length(v)) }))
  res[[r]] <- d; man[[r]] <- data.table(regional_level = r, lat = round(lat, 4), lon = round(lon, 4), years = nrow(d), accessed = format(Sys.Date())) }
res <- rbindlist(res); fwrite(res, paste0(out, "landcover_annual.csv")); fwrite(rbindlist(man), paste0(out, "landcover_requests.csv"))
v <- res[, .(years = .N, woody_mean = mean(woody), woody_sd = sd(woody), human_mean = mean(human), human_sd = sd(human)), regional_level]; v <- merge(v, feas, by = "regional_level"); print(v[order(extent_km)], digits = 2)
