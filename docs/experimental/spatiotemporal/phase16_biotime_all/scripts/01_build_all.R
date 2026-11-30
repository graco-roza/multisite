# BioTIME -> cell-year incidence communities for every eligible study at 0.25 degrees, no rarefaction; study descriptors for the meta-analysis.
suppressMessages(library(data.table)); S <- Sys.getenv("P16_DIR"); seed <- as.integer(Sys.getenv("P16_SEED", "16")); sfx <- Sys.getenv("P16_SUFFIX", ""); G <- 0.25; set.seed(seed)
D <- Sys.getenv("P16_BIOTIME"); out <- "docs/experimental/spatiotemporal/phase16_biotime_all/results/"
x <- as.data.table(readRDS(file.path(D, "biotime_v2_rawdata_2025.rds")))[YEAR >= 2001 & !is.na(LATITUDE) & !is.na(LONGITUDE) & resolution == "species", .(STUDY_ID, YEAR, LATITUDE, LONGITUDE, sp = valid_name, smp = paste(SAMPLE_DESC, MONTH, DAY))]
m <- fread(file.path(D, "biotime_v2_metadata_2025.csv"), select = c("STUDY_ID", "TITLE", "REALM", "TAXA")); x[, cell := paste(floor(LATITUDE / G), floor(LONGITUDE / G))]
regs <- list(); info <- list()
for (s in unique(x$STUDY_ID)) { d <- x[STUDY_ID == s]; cy <- d[, .(nsmp = uniqueN(smp), nsp = uniqueN(sp)), .(cell, YEAR)]; cc <- cy[, .(ny = .N), cell]
  if (nrow(cc) > 300) { cc[, r := runif(.N)]; cc <- cc[order(-ny, r)][1:300]; capped <- TRUE } else capped <- FALSE
  d <- d[cell %in% cc$cell]; cy <- cy[cell %in% cc$cell]; ny <- uniqueN(cy$YEAR); nc <- uniqueN(cy$cell); spn <- sort(unique(d$sp))
  elig <- ny >= 3 && nc >= 4 && nrow(cy) >= 30 && length(spn) >= 10
  ce <- unique(d[, .(cell, lat = (floor(LATITUDE / G) + .5) * G, lon = (floor(LONGITUDE / G) + .5) * G)])[, .SD[1], cell]; xy <- as.matrix(ce[, .(lat, lon)]); rownames(xy) <- ce$cell
  rep <- cy[, .N, cell]; yy <- cy[, .N, YEAR]; mm <- m[STUDY_ID == s]
  ext <- if (nrow(ce) > 1) { la <- ce$lat * pi / 180; max(sapply(seq_len(nrow(ce)), function(i) max(6371 * acos(pmin(1, sin(la[i]) * sin(la) + cos(la[i]) * cos(la) * cos((ce$lon[i] - ce$lon) * pi / 180)))))) } else 0
  info[[as.character(s)]] <- data.table(study = s, regional_level = paste0("S", s), title = mm$TITLE, realm = mm$REALM, taxon = mm$TAXA, eligible = elig, capped = capped, years = ny, first = min(cy$YEAR), last = max(cy$YEAR), duration = max(cy$YEAR) - min(cy$YEAR) + 1L, cells = nc, cell_years = nrow(cy),
    cells_per_year_median = as.numeric(median(yy$N)), cells_per_year_max = max(yy$N), share_cells_repeated = mean(rep$N >= 2), share_cellyears_in_repeated = sum(rep$N[rep$N >= 2]) / nrow(cy), extent_km = ext, species = length(spn),
    samples_mean = mean(cy$nsmp), samples_cv = if (nrow(cy) > 1) sd(cy$nsmp) / mean(cy$nsmp) else NA_real_, richness_mean = mean(cy$nsp), richness_effort_r = if (nrow(cy) > 2 && sd(cy$nsmp) > 0) cor(cy$nsp, cy$nsmp) else NA_real_)
  if (!elig) next
  d[, key := paste(cell, YEAR, sep = "|")]; k <- unique(d[, .(cell, YEAR, key)]); X <- matrix(0L, nrow(k), length(spn), dimnames = list(k$key, spn)); X[cbind(match(d$key, k$key), match(d$sp, spn))] <- 1L
  regs[[paste0("S", s)]] <- list(records = data.frame(site = k$cell, time = k$YEAR), X = X, coords = xy[unique(k$cell), , drop = FALSE], realm = mm$REALM, taxon = mm$TAXA, dataset_id = mm$TITLE, years = sort(unique(k$YEAR))) }
info <- rbindlist(info); saveRDS(regs, file.path(S, paste0("p16_regions", sfx, ".rds"))); fwrite(info, paste0(out, "study_structure", sfx, ".csv"))
cat(nrow(info), "studies;", info[eligible == TRUE, .N], "eligible;", info[eligible == TRUE, sum(cells)], "cells;", info[eligible == TRUE, sum(cell_years)], "cell-years\n"); print(info[eligible == TRUE, .(studies = .N, median_years = median(years), median_cells = median(cells), median_repeat = round(median(share_cells_repeated), 2)), .(realm, taxon)][order(-studies)])
