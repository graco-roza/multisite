# Pilot region set and site-year communities (incidence) from the Phase XII rebuild.
suppressMessages(library(data.table)); D <- Sys.getenv("ST12_DIR"); R12 <- "docs/experimental/spatiotemporal/phase12_blowes_benchmark/results/"; out <- "docs/experimental/spatiotemporal/phase13_environment_pilot/results/"
feas <- fread(paste0(R12, "environment_feasibility.csv"))[n_years >= 10]
ms <- as.data.table(readRDS(file.path(D, "MS/data/communities_standardised.rds")))[, .(dataset_id = as.character(dataset_id), regional = as.character(regional), local = as.character(local), year = as.integer(year), species = as.character(species), value)]
ms[, regional_level := paste(dataset_id, regional, sep = "_")]; ms <- ms[regional_level %in% feas$regional_level & value > 0]
md <- unique(as.data.table(readRDS(file.path(D, "MS/data/metadata_standardised.rds")))[, .(dataset_id = as.character(dataset_id), regional = as.character(regional), local = as.character(local), lat = as.numeric(as.character(latitude)), lon = as.numeric(as.character(longitude)), realm = as.character(realm), taxon = as.character(taxon))], by = c("dataset_id", "regional", "local"))
regs <- list(); info <- list(); dropped <- list()
for (r in feas$regional_level) { d <- ms[regional_level == r]; sy <- unique(d[, .(local, year)]); yrs <- sy[, .(n = .N), year][n >= 4, year]; d <- d[year %in% yrs]; ny <- length(yrs)
  cnt <- unique(d[, .(local, year)])[, .N, local]; core <- cnt[N >= .7 * ny, local]; d <- d[local %in% core]
  if (length(core) < 4 || ny < 10 || uniqueN(d$species) < 10) { dropped[[r]] <- data.table(regional_level = r, years = ny, stable_sites = length(core), species = uniqueN(d$species)); next }   # pilot needs a stable site set, 10 years and 10 species
  k <- unique(d[, .(local, year)]); k[, key := paste(local, year, sep = "|")]; sp <- sort(unique(d$species)); X <- matrix(0L, nrow(k), length(sp), dimnames = list(k$key, sp)); X[cbind(match(paste(d$local, d$year, sep = "|"), k$key), match(d$species, sp))] <- 1L
  m <- md[dataset_id == d$dataset_id[1] & regional == d$regional[1] & local %in% core]; xy <- as.matrix(m[, .(lat, lon)]); rownames(xy) <- m$local
  regs[[r]] <- list(records = data.frame(site = k$local, time = k$year), X = X, coords = xy[unique(k$local), , drop = FALSE], realm = m$realm[1], taxon = m$taxon[1], dataset_id = d$dataset_id[1], centroid = colMeans(xy), years = sort(unique(k$year)))
  info[[r]] <- data.table(regional_level = r, dataset_id = d$dataset_id[1], realm = m$realm[1], taxon = m$taxon[1], years = ny, first = min(yrs), last = max(yrs), sites = length(core), site_years = nrow(k), species = length(sp), lat = mean(xy[, 1]), lon = mean(xy[, 2])) }
saveRDS(regs, file.path(D, "p13_regions.rds")); info <- rbindlist(info); fwrite(info, paste0(out, "pilot_regions.csv")); print(info[, .(regions = .N, datasets = uniqueN(dataset_id), median_years = as.numeric(median(years)), median_sites = as.numeric(median(sites))), realm]); cat("total", nrow(info), "regions\n")

fwrite(rbindlist(dropped), paste0(out, "pilot_regions_dropped.csv")); cat("dropped", length(dropped), "regions (no stable site set, fewer than 10 years or fewer than 10 species)\n")
