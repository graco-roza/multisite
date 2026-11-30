# MODIS MCD12Q1 (IGBP) woody and human-dominated fractions within 2 km of each cell centroid, 2001-2022, ORNL DAAC subset service. Only public dataset coordinates are sent.
suppressMessages({library(data.table); library(jsonlite)}); D <- Sys.getenv("P15_DIR"); out <- "docs/experimental/spatiotemporal/phase15_biotime_cells/results/"
regs <- readRDS(file.path(D, "p15_regions.rds")); dir.create(file.path(D, "p15_landcover"), showWarnings = FALSE); res <- list(); woody <- c(1, 2, 3, 4, 5, 8, 9); human <- c(12, 13, 14); n <- 0
for (r in names(regs)) { x <- regs[[r]]; if (x$realm == "Marine") next
  for (cl in rownames(x$coords)) { lat <- x$coords[cl, 1]; lon <- x$coords[cl, 2]; f <- file.path(D, "p15_landcover", paste0(make.names(paste(r, cl)), ".rds")); got <- list()
    if (file.exists(f)) got <- readRDS(f) else { for (ch in split(2001:2022, ceiling(seq_along(2001:2022) / 8))) {
        u <- sprintf("https://modis.ornl.gov/rst/api/v1/MCD12Q1/subset?latitude=%.4f&longitude=%.4f&startDate=A%d001&endDate=A%d001&kmAboveBelow=2&kmLeftRight=2&band=LC_Type1", lat, lon, min(ch), max(ch))
        j <- NULL; for (k in 1:4) { j <- tryCatch(fromJSON(u, simplifyVector = FALSE), error = function(e) NULL); if (!is.null(j$subset)) break; Sys.sleep(5 * k) }
        if (is.null(j$subset)) { message("failed ", r, " ", cl, " ", min(ch)); next }; for (s in j$subset) got[[as.character(as.integer(substr(s$calendar_date, 1, 4)))]] <- unlist(s$data); Sys.sleep(1) }
      if (length(got) == 22) saveRDS(got, f) }
    if (!length(got)) next
    res[[paste(r, cl)]] <- rbindlist(lapply(names(got), function(y) { v <- got[[y]]; v <- v[v <= 17]; data.table(regional_level = r, site = cl, year = as.integer(y), woody = mean(v %in% woody), human = mean(v %in% human)) })); n <- n + 1; if (n %% 25 == 0) cat(n, "cells\n") } }
res <- rbindlist(res); fwrite(res, paste0(out, "landcover_cell_year.csv")); cat("cells with land cover:", uniqueN(res[, .(regional_level, site)]), "\n")
