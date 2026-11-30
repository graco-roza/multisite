# BioTIME studies -> cell-year incidence communities with sample-based rarefaction (see PREDECLARED.md).
suppressMessages(library(data.table)); S <- Sys.getenv("P15_DIR"); seed <- as.integer(Sys.getenv("P15_SEED", "15")); sfx <- Sys.getenv("P15_SUFFIX", "")
x <- readRDS(file.path(S, "sub12.rds")); setDT(x); x <- x[resolution == "species"]
m <- fread(Sys.getenv("P15_META"), select = c("STUDY_ID", "TITLE", "REALM", "TAXA")); m[, dataset := TITLE]
x[, sample := paste(SAMPLE_DESC, YEAR, MONTH, DAY)]; regs <- list(); info <- list(); set.seed(seed)
for (s in unique(x$STUDY_ID)) { d <- x[STUDY_ID == s]; ns <- d[, .(n = uniqueN(sample)), .(cell, YEAR)]; ny <- ns[, .(y = .N), cell]; ref <- ns[cell %in% ny[y >= 15, cell], n]
  k <- max(1L, min(10L, as.integer(floor(quantile(ref, .25))))); keep <- ns[n >= k]; ny2 <- keep[, .(y = .N), cell]; cells <- ny2[y >= 15, cell]; keep <- keep[cell %in% cells]
  if (length(cells) < 8) { info[[as.character(s)]] <- data.table(study = s, k = k, cells = length(cells), status = "fewer than 8 cells"); next }
  d <- merge(d, keep[, .(cell, YEAR)], by = c("cell", "YEAR")); sp <- d[, .(sample = list(unique(sample))), .(cell, YEAR)]
  pick <- sp[, .(drawn = list(sample(sample[[1]], k))), .(cell, YEAR)]; setkey(pick, cell, YEAR)
  d[, key := paste(cell, YEAR, sep = "|")]; pk <- pick[, .(key = paste(cell, YEAR, sep = "|"), drawn)]; dr <- pk[, .(sample = unlist(drawn)), key]; d <- merge(d, dr, by = c("key", "sample"))
  k2 <- unique(d[, .(cell, YEAR, key)]); spn <- sort(unique(d$valid_name)); if (length(spn) < 10) { info[[as.character(s)]] <- data.table(study = s, k = k, cells = length(cells), status = "fewer than 10 species"); next }
  X <- matrix(0L, nrow(k2), length(spn), dimnames = list(k2$key, spn)); X[cbind(match(d$key, k2$key), match(d$valid_name, spn))] <- 1L
  cen <- d[, .(lat = mean(LATITUDE), lon = mean(LONGITUDE)), cell]; xy <- as.matrix(cen[, .(lat, lon)]); rownames(xy) <- cen$cell
  mm <- m[STUDY_ID == s]; yrs <- sort(unique(k2$YEAR)); nm <- paste0("S", s)
  regs[[nm]] <- list(records = data.frame(site = k2$cell, time = k2$YEAR), X = X, coords = xy[unique(k2$cell), , drop = FALSE], realm = mm$REALM, taxon = mm$TAXA, dataset_id = mm$dataset, centroid = colMeans(xy), years = yrs, k = k)
  info[[as.character(s)]] <- data.table(study = s, regional_level = nm, dataset_id = mm$dataset, realm = mm$REALM, taxon = mm$TAXA, k = k, cells = length(cells), years = length(yrs), first = min(yrs), last = max(yrs), site_years = nrow(k2), species = length(spn), status = "kept") }
saveRDS(regs, file.path(S, paste0("p15_regions", sfx, ".rds"))); info <- rbindlist(info, fill = TRUE); fwrite(info, paste0("docs/experimental/spatiotemporal/phase15_biotime_cells/results/regions", sfx, ".csv")); print(info)
