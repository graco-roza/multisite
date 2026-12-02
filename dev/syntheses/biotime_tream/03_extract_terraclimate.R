# TerraClimate predictors for every site-year, by remote subsetting (OPeNDAP, NKN THREDDS aggregation 1950 to present). Only the grid cells around the original site coordinates are read; no files are downloaded.
#   temperature_max = mean of monthly tmax over the 12 months before the reference month; precipitation = sum of monthly ppt over the same 12 months.
#   Reference month = median sampling month of the site-year; when it is unknown, the 12 months ending in December of the sampling year are used.
#   A site whose own grid cell is empty (coast, large lake) takes the nearest non-empty cell; this is recorded.
# The same script serves TREAM and BioTIME (prepared/<tag>_site_years.csv with site, lon, lat, year, month_ref; prepared/<tag>_extraction_scope.csv, when present, restricts the site-years).
# Reads go by 1 degree block (all months of the block's cells in one request); each block is checkpointed, so an interrupted run resumes.
# Usage: Rscript dev/syntheses/biotime_tream/03_extract_terraclimate.R tream
source("dev/syntheses/biotime_tream/00_common.R"); suppressMessages(library(ncdf4))
tag <- commandArgs(TRUE)[1]; if (is.na(tag)) tag <- "tream"; nmax <- as.integer(Sys.getenv("TC_MAX_BLOCKS", "0"))
URL <- function(v) paste0("https://tds-proxy.nkn.uidaho.edu/thredds/dodsC/agg_terraclimate_", v, "_1950_CurrentYear_GLOBE.nc")
CK <- file.path(PREP, paste0("terraclimate_ckpt_", tag)); dir.create(CK, showWarnings = FALSE)
sy <- fread(file.path(PREP, paste0(tag, "_site_years.csv"))); sy[, site := as.character(site)]
sc <- file.path(PREP, paste0(tag, "_extraction_scope.csv")); if (file.exists(sc)) { scope <- fread(sc); sy <- sy[paste(site, year) %in% scope[, paste(site, year)]] }
sites <- unique(sy[, .(site, lon, lat)]); stopifnot(!anyDuplicated(sites$site)); sites[, `:=`(bx = floor(lon), by = floor(lat))]
blocks <- unique(sites[, .(bx, by)]); setorder(blocks, bx, by); if (nmax > 0) { blocks <- blocks[seq_len(min(nmax, .N))]; sites <- sites[paste(bx, by) %in% blocks[, paste(bx, by)]]; sy <- sy[site %in% sites$site] }
open_var <- function(v) { for (k in 1:5) { nc <- tryCatch(nc_open(URL(v)), error = function(e) NULL); if (!is.null(nc)) return(nc); Sys.sleep(10 * k) }; stop("could not open TerraClimate ", v) }
out <- list()
for (v in c("tmax", "ppt")) {
  nc <- open_var(v); lonv <- ncvar_get(nc, "lon"); latv <- ncvar_get(nc, "lat"); tm <- ncvar_get(nc, "time"); nt <- length(tm); d0 <- as.Date("1900-01-01") + tm[1]
  first <- as.integer(format(d0, "%Y")) * 12L + as.integer(format(d0, "%m")) - 1L; t0 <- Sys.time(); cat(v, ":", nrow(blocks), "block reads for", nrow(sites), "sites\n")
  ser <- vector("list", nrow(sites)); names(ser) <- sites$site
  for (bi in seq_len(nrow(blocks))) {
    ck <- file.path(CK, sprintf("%s_%d_%d.rds", v, blocks$bx[bi], blocks$by[bi])); ids <- which(sites$bx == blocks$bx[bi] & sites$by == blocks$by[bi])
    if (file.exists(ck)) { r <- readRDS(ck); if (all(sites$site[ids] %in% names(r))) { ser[names(r)] <- r; next } }
    i1 <- which(lonv >= blocks$bx[bi] - 0.1 & lonv <= blocks$bx[bi] + 1.1); j1 <- which(latv >= blocks$by[bi] - 0.1 & latv <= blocks$by[bi] + 1.1)
    arr <- NULL; for (att in 1:4) { arr <- tryCatch(ncvar_get(nc, v, start = c(min(i1), min(j1), 1), count = c(length(i1), length(j1), nt)), error = function(e) NULL); if (!is.null(arr)) break; Sys.sleep(10 * att); nc_close(nc); nc <- open_var(v) }
    r <- list()
    if (!is.null(arr)) { dim(arr) <- c(length(i1), length(j1), nt); valid <- apply(arr, c(1, 2), function(z) !all(is.na(z)))
      for (s in ids) { d <- outer(lonv[i1], latv[j1], function(a2, b2) (a2 - sites$lon[s])^2 + (b2 - sites$lat[s])^2); ii <- which(d == min(d), arr.ind = TRUE)[1, ]; f <- 0L
        if (!valid[ii[1], ii[2]]) { d[!valid] <- Inf; if (all(is.infinite(d))) next; ii <- which(d == min(d), arr.ind = TRUE)[1, ]; f <- 1L }
        r[[sites$site[s]]] <- list(x = as.numeric(arr[ii[1], ii[2], ]), fallback = f) }
      saveRDS(r, ck) }
    ser[names(r)] <- r
    if (bi %% 25 == 0) cat(v, bi, "of", nrow(blocks), "blocks,", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n") }
  nc_close(nc)
  ref <- sy$year * 12L + fifelse(is.na(sy$month_ref), 13L, as.integer(sy$month_ref)) - 1L - first           # 0-based index of the reference month (13 = January of the next year when the month is unknown)
  out[[v]] <- vapply(seq_len(nrow(sy)), function(k) { r <- ser[[sy$site[k]]]; if (is.null(r)) return(NA_real_); w <- (ref[k] - 12L + 1L):ref[k]; if (min(w) < 1L || max(w) > length(r$x)) return(NA_real_); z <- r$x[w]; if (anyNA(z)) return(NA_real_); if (v == "tmax") mean(z) else sum(z) }, 0)
  if (v == "tmax") fb <- vapply(sites$site, function(s) if (is.null(ser[[s]])) NA_integer_ else ser[[s]]$fallback, 0L)
}
res <- sy[, .(site, year)]; res[, `:=`(temperature_max = out$tmax, precipitation = out$ppt)]; sfx <- if (nmax > 0) "_test" else ""
fwrite(res, file.path(PREP, paste0(tag, "_terraclimate", sfx, ".csv"))); fwrite(data.table(site = sites$site, nearest_cell_fallback = fb), file.path(PREP, paste0(tag, "_terraclimate_cell_fallback", sfx, ".csv")))
cat("site-years:", nrow(res), "| missing tmax:", sum(is.na(res$temperature_max)), "| missing ppt:", sum(is.na(res$precipitation)), "| sites using the nearest non-empty cell:", sum(fb == 1L, na.rm = TRUE), "| sites with no value:", sum(is.na(fb)), "\n")
