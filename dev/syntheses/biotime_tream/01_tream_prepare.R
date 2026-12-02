# TREAM side of the synthesis: sites, site-years, finest-consistent-resolution communities, exclusions and overlap checks.
# Rules to be applied identically to BioTIME (02_biotime_prepare.R, once BioTIME is available):
#  * original sampling coordinates are kept (no gridding, thinning or aggregation); site identity = the dataset's persistent site identifier plus fixed coordinates;
#  * within-site replicates (several sampling events in one site-year) are pooled: abundances are summed, presence is the union, and the number of events and the median sampling month are recorded;
#  * marine communities, upstream-catchment predictors and dam impacts are excluded; taxa are harmonised to the finest consistent resolution of each programme (reusing dev/case_studies/tream_haase2023/00_taxonomy.R).
source("dev/syntheses/biotime_tream/00_common.R"); source("dev/case_studies/tream_haase2023/00_taxonomy.R")
log <- list(); note <- function(step, what, n) log[[length(log) + 1L]] <<- data.table(step = step, what = what, n = n)
sl <- fread(file.path(TREAM_DIR, "TREAM_siteLevel.csv"), encoding = "Latin-1"); sl[, site := as.character(site_id)]; note("start", "rows in the site table", nrow(sl))
sl <- sl[!is.na(site_id)]; note("drop", "empty rows (no site identifier)", 1818L - nrow(sl))
tx <- fread(file.path(TREAM_DIR, "TREAM_allTaxa.csv"), encoding = "Latin-1"); setnames(tx, "site_id", "site"); tx[, site := as.character(site)]; note("start", "taxon records", nrow(tx))
tx <- tx[abundance > 0]; note("keep", "records with abundance > 0", nrow(tx))
tx[, month_range := !is.na(month) & is.na(suppressWarnings(as.integer(month)))]; note("check", "records whose month is a range (e.g. 6to8), treated as month missing", sum(tx$month_range)); tx[, month := suppressWarnings(as.integer(month))]
# --- site identity and coordinates
stopifnot(!anyDuplicated(sl$site)); stopifnot(all(unique(tx$site) %in% sl$site)); sl <- sl[site %in% unique(tx$site)]; note("keep", "sites with community records", nrow(sl))
sl <- sl[!is.na(Longitude_X) & !is.na(Latitude_Y)]; note("keep", "sites with coordinates", nrow(sl))
sl[, programme := study_id]; stopifnot(all(sl$programme != ""))
ctry <- tx[, .(n_country = uniqueN(country)), by = site]; note("check", "sites whose records name more than one country", sum(ctry$n_country > 1))
note("exclude", "freshwater only: no marine communities in TREAM", 0L)
note("exclude", "upstream catchment predictors (crop and urban upstream) and dam impact dropped from the predictor set", 0L)
# duplicated locations named in the data descriptor, and sites of different programmes at the same place
dup_desc <- c("100000309", "100000308"); sl[, excluded := fifelse(site %in% dup_desc, "duplicate location named in the descriptor", NA_character_)]
yrs <- tx[, .(first = min(year), last = max(year), n_years = uniqueN(year)), by = site]; sl <- merge(sl, yrs, by = "site")
rad <- pi / 180; hav <- function(lo1, la1, lo2, la2) { a <- sin((la2 - la1) * rad / 2)^2 + cos(la1 * rad) * cos(la2 * rad) * sin((lo2 - lo1) * rad / 2)^2; 12742 * asin(sqrt(pmin(1, a))) }
pairs <- rbindlist(lapply(seq_len(nrow(sl)), function(i) { o <- which(sl$programme != sl$programme[i] & seq_len(nrow(sl)) > i); if (!length(o)) return(NULL); d <- hav(sl$Longitude_X[i], sl$Latitude_Y[i], sl$Longitude_X[o], sl$Latitude_Y[o]); k <- d < 5
  if (!any(k)) return(NULL); data.table(site_a = sl$site[i], site_b = sl$site[o[k]], programme_a = sl$programme[i], programme_b = sl$programme[o[k]], km = d[k], years_a = sl$n_years[i], years_b = sl$n_years[o[k]], first_a = sl$first[i], last_a = sl$last[i], first_b = sl$first[o[k]], last_b = sl$last[o[k]]) }))
pairs[, year_overlap := pmax(0, pmin(last_a, last_b) - pmax(first_a, first_b) + 1)]; fwrite(pairs[order(km)], file.path(RES, "tream_overlap_candidate_pairs_within_5km.csv"))
dupes <- pairs[km <= RULES$duplicate_site_km & year_overlap > 0]
# keep the site with the longer record (ties: lower identifier); remove the other from the synthesis
drop <- dupes[, .(drop = if (years_a > years_b || (years_a == years_b && site_a < site_b)) site_b else site_a), by = .(site_a, site_b)]$drop
sl[site %in% drop & is.na(excluded), excluded := paste0("same place (<= ", RULES$duplicate_site_km * 1000, " m) as a site of another programme with a longer record")]
note("exclude", "sites that duplicate a site of another programme (<= 100 m, overlapping years)", sum(grepl("same place", sl$excluded)))
note("exclude", "duplicate locations named in the descriptor", sum(grepl("descriptor", sl$excluded)))
# programme-level overlap: share of a programme's sites that are duplicated by another programme
po <- sl[, .(sites = .N, duplicated = sum(grepl("same place", excluded))), by = programme][, share_duplicated := duplicated / sites]; fwrite(po, file.path(RES, "tream_programme_duplicate_sites.csv"))
keep <- sl[is.na(excluded), site]; fwrite(sl[, .(site, programme, country = Country, river = River, lon = Longitude_X, lat = Latitude_Y, first_year = first, last_year = last, years = n_years, taxonomic_resolution_metadata = TaxonomicRes, excluded)], file.path(PREP, "tream_sites.csv"))
note("keep", "sites retained", length(keep)); tx <- tx[site %in% keep]; tx <- merge(tx, sl[, .(site, programme)], by = "site"); note("keep", "records retained", nrow(tx))
# --- within-site replicates: sampling events per site-year
ev <- unique(tx[, .(site, year, day, month, month_range)]); evn <- ev[, .(events = .N, month_ref = if (all(is.na(month))) NA_integer_ else as.integer(round(median(month, na.rm = TRUE))), months_missing = any(is.na(month)), month_range = any(month_range), months = uniqueN(month[!is.na(month)])), by = .(site, year)]
# --- finest consistent taxonomic resolution per programme (same harmonisation as the TREAM case study)
tx <- add_ranks(tx); tx <- rbindlist(lapply(split(tx, tx$programme), harmonise_programme))
cm <- tx[, .(abundance = sum(abundance)), by = .(site, programme, year, taxon = node)]
fwrite(cm, file.path(PREP, "tream_community_finest_long.csv.gz"))
sy <- cm[, .(taxa = .N, abundance = sum(abundance)), by = .(site, programme, year)]; sy <- merge(sy, evn, by = c("site", "year")); sy <- merge(sy, sl[, .(site, lon = Longitude_X, lat = Latitude_Y)], by = "site"); setorder(sy, programme, site, year)
fwrite(sy, file.path(PREP, "tream_site_years.csv")); note("keep", "site-years retained", nrow(sy)); fwrite(rbindlist(log), file.path(RES, "tream_preparation_log.csv"))
cat("TREAM prepared:", uniqueN(sy$programme), "programmes,", uniqueN(sy$site), "sites,", nrow(sy), "site-years\n"); print(rbindlist(log))
