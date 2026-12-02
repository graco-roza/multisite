# ESA CCI land cover predictors for every site-year by reading only small windows of the open cloud-optimized GeoTIFFs on Microsoft Planetary Computer (anonymous; no whole files are downloaded).
#   agriculture_cover = percentage of the valid pixels inside a 5 km radius circle around the original site coordinates that are cropland (CCI classes 10, 11, 12, 20, 30);
#   urban_cover       = percentage of those pixels that are urban areas (class 190). No-data pixels (0) are excluded from the denominator; water (210) is kept.
# The maps there cover 1992-2020, so other years get no value. The same script serves TREAM and BioTIME (prepared/<tag>_site_years.csv; prepared/<tag>_extraction_scope.csv restricts it when present).
# Sites of the same year inside the same 1 degree block share one window read; every read is checkpointed, so an interrupted run resumes.
# Usage: Rscript dev/syntheses/biotime_tream/04_extract_landcover.R tream
source("dev/syntheses/biotime_tream/00_common.R"); suppressMessages({library(terra); library(sf); library(httr)}); sf_use_s2(TRUE)
tag <- commandArgs(TRUE)[1]; if (is.na(tag)) tag <- "tream"; nmax <- as.integer(Sys.getenv("LC_MAX_BLOCKS", "0")); CK <- file.path(PREP, paste0("landcover_ckpt_", tag)); dir.create(CK, showWarnings = FALSE)
sy <- fread(file.path(PREP, paste0(tag, "_site_years.csv"))); sy[, site := as.character(site)]
sc <- file.path(PREP, paste0(tag, "_extraction_scope.csv")); if (file.exists(sc)) { scope <- fread(sc); sy <- sy[paste(site, year) %in% scope[, paste(site, year)]] }
sy <- unique(sy[, .(site, lon, lat, year)]); sy <- sy[year >= RULES$esacci_first & year <= RULES$esacci_last]
sy[, `:=`(bx = floor(lon), by = floor(lat))]; tasks <- unique(sy[, .(year, bx, by)]); setorder(tasks, year, bx, by); if (nmax > 0) tasks <- tasks[seq_len(min(nmax, .N))]
cat("site-years inside the map years:", nrow(sy), "| window reads (year x 1-degree block):", nrow(tasks), "\n")
token <- NULL; tok_exp <- Sys.time()
get_token <- function() { if (is.null(token) || Sys.time() > tok_exp) { j <- content(GET("https://planetarycomputer.microsoft.com/api/sas/v1/token/landcoverdata/esa-cci-lc", timeout(60)), as = "parsed"); token <<- j$token; tok_exp <<- Sys.time() + 1800 }; token }
href_cache <- new.env()
href <- function(year, lon, lat) {
  key <- paste(year, floor(lon / 45), floor(lat / 45)); if (!is.null(href_cache[[key]])) return(href_cache[[key]])
  r <- POST("https://planetarycomputer.microsoft.com/api/stac/v1/search", body = list(collections = list("esa-cci-lc"), bbox = c(lon - 0.01, lat - 0.01, lon + 0.01, lat + 0.01), datetime = sprintf("%d-01-01T00:00:00Z/%d-12-31T23:59:59Z", year, year), limit = 1), encode = "json", timeout(60))
  f <- jsonlite::fromJSON(content(r, as = "text", encoding = "UTF-8"), simplifyVector = FALSE)$features; h <- if (length(f)) f[[1]]$assets$lccs_class$href else NA_character_; href_cache[[key]] <- h; h }
circle_stats <- function(r, lon, lat) {                                      # pixel shares inside the radius around one coordinate
  b <- st_buffer(st_sfc(st_point(c(lon, lat)), crs = 4326), RULES$radius_km * 1000); v <- vect(b); e <- tryCatch(terra::extract(r, v, ID = FALSE, touches = FALSE), error = function(e) NULL)
  if (is.null(e) || !nrow(e)) return(c(n = 0, agri = NA, urban = NA)); x <- e[[1]]; x <- x[!is.na(x) & x != 0]; if (!length(x)) return(c(n = 0, agri = NA, urban = NA))
  c(n = length(x), agri = 100 * mean(x %in% RULES$esacci_agriculture), urban = 100 * mean(x %in% RULES$esacci_urban)) }
res <- vector("list", nrow(tasks)); t0 <- Sys.time()
for (k in seq_len(nrow(tasks))) {
  ck <- file.path(CK, sprintf("%d_%d_%d.rds", tasks$year[k], tasks$bx[k], tasks$by[k])); s <- sy[year == tasks$year[k] & bx == tasks$bx[k] & by == tasks$by[k]]; out <- NULL
  if (file.exists(ck)) { r0 <- readRDS(ck); if (all(s$site %in% r0$site)) { res[[k]] <- r0[site %in% s$site]; next } }
  for (attempt in 1:3) { out <- tryCatch({ h <- href(tasks$year[k], mean(s$lon), mean(s$lat)); if (is.na(h)) stop("no tile")
      r <- rast(paste0("/vsicurl/", h, "?", get_token())); pad <- 0.1; tf <- tempfile(fileext = ".tif"); w <- crop(r, ext(min(s$lon) - pad, max(s$lon) + pad, min(s$lat) - pad, max(s$lat) + pad), filename = tf); w <- rast(tf)
      st <- t(vapply(seq_len(nrow(s)), function(i) circle_stats(w, s$lon[i], s$lat[i]), c(n = 0, agri = 0, urban = 0))); unlink(tf)
      data.table(site = s$site, year = s$year, pixels = st[, "n"], agriculture_cover = st[, "agri"], urban_cover = st[, "urban"]) }, error = function(e) { Sys.sleep(5 * attempt); NULL }); if (!is.null(out)) break }
  if (is.null(out)) out <- data.table(site = s$site, year = s$year, pixels = NA_real_, agriculture_cover = NA_real_, urban_cover = NA_real_) else saveRDS(out, ck)
  res[[k]] <- out
  if (k %% 25 == 0) cat(k, "of", nrow(tasks), "window reads,", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n") }
lc <- rbindlist(res); fwrite(lc, file.path(PREP, paste0(tag, "_landcover", if (nmax > 0) "_test", ".csv")))
cat("site-years:", nrow(lc), "| without value:", sum(is.na(lc$agriculture_cover)), "| median pixels in the circle:", median(lc$pixels, na.rm = TRUE), "\n")
