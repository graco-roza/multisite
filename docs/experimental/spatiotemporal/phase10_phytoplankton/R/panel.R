# Lake-year communities from the SYKE phytoplankton table. Absent taxa are NA in the source and become 0 here.
st10_predictors <- c("log_tp", "log_tn", "log_colour", "ph")
st10_panel <- function(dir = Sys.getenv("ST10_DIR"), years = 1990:2025, months = 6:9) {
  w <- data.table::fread(file.path(dir, "phyto_wide.csv")); w[, `:=`(year = as.integer(substr(eventDate, 1, 4)), month = as.integer(substr(eventDate, 6, 7)))]
  w <- w[month %in% months & year %in% years]; tax <- setdiff(names(w), c("samplingID", "waterQualityStationID", "eventDate", "decimalLatitude", "decimalLongitude", "year", "month"))
  key <- paste(w$waterQualityStationID, w$year); ky <- unique(key); idx <- match(key, ky)
  M <- as.matrix(w[, ..tax]); M[is.na(M)] <- 0; ab <- rowsum(M, idx, reorder = TRUE); rownames(ab) <- NULL   # summed abundance over samples of a lake-year
  ev <- w[, .(lat = median(decimalLatitude), lon = median(decimalLongitude)), .(site = waterQualityStationID)]
  e <- data.table::data.table(site = w$waterQualityStationID[match(ky, key)], year = w$year[match(ky, key)])
  v <- data.table::fread(file.path(dir, "syke_vesla_wide.csv"), select = c("Site_Id", "year", "month", "SampleDepth_m", "total_phosphorus", "total_nitrogen", "colour", "pH"))
  v <- v[month %in% months & SampleDepth_m <= 5 & year %in% years, .(tp = mean(total_phosphorus, na.rm = TRUE), tn = mean(total_nitrogen, na.rm = TRUE), colour = mean(colour, na.rm = TRUE), ph = mean(pH, na.rm = TRUE)), .(site = Site_Id, year)]
  v[] <- lapply(v, function(x) replace(x, is.nan(x), NA)); k <- match(paste(e$site, e$year), paste(v$site, v$year))
  E <- cbind(log_tp = log(v$tp[k]), log_tn = log(v$tn[k]), log_colour = log(v$colour[k] + 1), ph = v$ph[k]); E[!is.finite(E)] <- NA
  list(events = e, matrix = ab, env = E, coords = ev)
}
st10_input <- function(b, eligible = complete.cases(b$env)) {
  ev <- b$events[eligible]; site <- as.character(ev$site)
  p <- st5_input(data.frame(site = site, time = ev$year), abundance = b$matrix[eligible, , drop = FALSE], env = b$env[eligible, ])
  xy <- as.matrix(b$coords[match(ev$site, b$coords$site), .(lat, lon)]); rownames(xy) <- site; xy <- xy[!duplicated(site), , drop = FALSE]; colnames(xy) <- c("latitude", "longitude")
  list(p = p, coords = xy, events = ev)
}
