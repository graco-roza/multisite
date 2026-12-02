# BioTIME side of the synthesis (v2, 2025), with the same rules as 01_tream_prepare.R:
#  * marine studies excluded (REALM == "Marine"); all taxa groups of terrestrial and freshwater studies are kept;
#  * site = study + original coordinates (rounded to 4 decimals, about 10 m, only to give each location one identifier); no gridding, thinning or aggregation; sites sampled in a single year are not persistent and are set aside;
#  * within-site replicates pooled per site-year (abundances summed, presence as the union; events = distinct sample, day and month; month_ref = median sampling month, NA if unknown);
#  * finest consistent taxonomic resolution per study: BioTIME carries no lineage table, so only genus and species can be harmonised (a species is merged into its genus when the study also records that genus at genus level);
#    records identified only above genus level cannot be assigned to a lineage and are dropped (their share is reported per study);
#  * duplicates are removed: the same place (<= 100 m), overlapping years and the same taxonomic group, against TREAM (freshwater invertebrates; TREAM kept) and between BioTIME studies (the longer record is kept).
#    Sites shared with a different taxonomic group (for example fish surveys at TREAM invertebrate sites) are listed but kept: they are different communities, not duplicated records.
INVERT <- c("Terrestrial/freshwater invertebrates", "Invertebrates", "Freshwater invertebrates", "Marine/freshwater invertebrates")
source("dev/syntheses/biotime_tream/00_common.R")
log <- list(); note <- function(step, what, n) log[[length(log) + 1L]] <<- data.table(step = step, what = what, n = n)
b <- as.data.table(readRDS(file.path(BIOTIME_DIR, "biotime_v2_rawdata_2025.rds"))); m <- fread(file.path(BIOTIME_DIR, "biotime_v2_metadata_2025.csv"), encoding = "Latin-1")
note("start", "records in BioTIME v2", nrow(b)); note("start", "studies", uniqueN(b$STUDY_ID))
marine <- m[REALM == "Marine", STUDY_ID]; note("exclude", "marine studies", length(marine)); note("exclude", "records of marine studies", sum(b$STUDY_ID %in% marine)); b <- b[!STUDY_ID %in% marine]
b <- b[!is.na(LATITUDE) & !is.na(LONGITUDE) & abs(LATITUDE) <= 90 & abs(LONGITUDE) <= 180 & !(LATITUDE == 0 & LONGITUDE == 0)]; note("keep", "records with valid coordinates", nrow(b))
b[, present := (!is.na(ABUNDANCE) & ABUNDANCE > 0) | (!is.na(BIOMASS) & BIOMASS > 0)]; note("drop", "records with neither abundance nor biomass above zero", sum(!b$present)); b <- b[present == TRUE]
b[, abund := fifelse(!is.na(ABUNDANCE) & ABUNDANCE > 0, ABUNDANCE, 0)]
b[, site := paste(STUDY_ID, sprintf("%.4f", round(LATITUDE, 4)), sprintf("%.4f", round(LONGITUDE, 4)), sep = "_")]
# --- persistence of site identity: a site must be sampled in at least two different years
sy0 <- b[, .(years = uniqueN(YEAR)), by = .(STUDY_ID, site)]; note("check", "sites before the persistence filter", nrow(sy0)); note("exclude", "sites sampled in a single year (not persistent)", sum(sy0$years < 2L))
persist <- sy0[years >= 2L, site]; b <- b[site %in% persist]; note("keep", "persistent sites", length(persist)); note("keep", "records at persistent sites", nrow(b))
# --- taxonomic harmonisation: genus and species only (see header)
b[, rank := fifelse(resolution == "species" | resolution == "genus/sp", "species", fifelse(resolution == "genus", "genus", "above_genus"))]
above <- b[, .(share_above_genus_records = mean(rank == "above_genus"), share_above_genus_abundance = sum(abund[rank == "above_genus"]) / sum(abund)), by = STUDY_ID]
note("drop", "records identified only above genus level", sum(b$rank == "above_genus")); b <- b[rank != "above_genus"]
b[, genus := sub(" .*$", "", valid_name)]
gen_study <- unique(b[rank == "genus", .(STUDY_ID, genus)])[, merge_into_genus := TRUE]
b <- merge(b, gen_study, by = c("STUDY_ID", "genus"), all.x = TRUE); b[, taxon_final := fifelse(rank == "species" & merge_into_genus %in% TRUE, genus, valid_name)]
note("harmonise", "records merged from species into their genus", sum(b$rank == "species" & b$merge_into_genus %in% TRUE))
# --- site-year table with replicates pooled
ev <- b[, .(events = uniqueN(paste(SAMPLE_DESC, DAY, MONTH)), month_ref = if (all(is.na(MONTH))) NA_integer_ else as.integer(round(median(MONTH, na.rm = TRUE))), months_missing = mean(is.na(MONTH))), by = .(site, STUDY_ID, YEAR)]
cm <- b[, .(abundance = sum(abund), abundance_available = any(abund > 0)), by = .(site, STUDY_ID, YEAR, taxon = taxon_final)]
sy <- cm[, .(taxa = .N, abundance = sum(abundance), abundance_available = any(abundance_available)), by = .(site, STUDY_ID, YEAR)]; sy <- merge(sy, ev, by = c("site", "STUDY_ID", "YEAR"))
coords <- b[, .(lat = mean(LATITUDE), lon = mean(LONGITUDE), taxon_group = names(which.max(table(taxon)))), by = .(site, STUDY_ID)]
sy <- merge(sy, coords, by = c("site", "STUDY_ID")); setnames(sy, c("STUDY_ID", "YEAR"), c("programme", "year")); sy[, programme := as.character(programme)]
cm[, programme := as.character(STUDY_ID)]; cm[, STUDY_ID := NULL]; setnames(cm, "YEAR", "year"); rm(b); gc()
note("keep", "site-years", nrow(sy)); note("keep", "sites", uniqueN(sy$site)); note("keep", "studies", uniqueN(sy$programme))
# --- overlap with TREAM: BioTIME sites within 5 km of a retained TREAM site are listed; within 100 m, overlapping years and the same taxonomic group they are duplicates (TREAM kept)
tr <- fread(file.path(PREP, "tream_sites.csv")); tr <- tr[is.na(excluded) | excluded == ""]; rad <- pi / 180
hav <- function(lo1, la1, lo2, la2) { a <- sin((la2 - la1) * rad / 2)^2 + cos(la1 * rad) * cos(la2 * rad) * sin((lo2 - lo1) * rad / 2)^2; 12742 * asin(sqrt(pmin(1, a))) }
bs <- unique(sy[, .(site, programme, lon, lat)]); bs <- bs[lon > min(tr$lon) - 0.5 & lon < max(tr$lon) + 0.5 & lat > min(tr$lat) - 0.5 & lat < max(tr$lat) + 0.5]
near <- rbindlist(lapply(seq_len(nrow(tr)), function(i) { k <- bs[abs(lat - tr$lat[i]) < 0.1 & abs(lon - tr$lon[i]) < 0.2]; if (!nrow(k)) return(NULL); d <- hav(tr$lon[i], tr$lat[i], k$lon, k$lat); k <- k[d <= 5]; if (!nrow(k)) return(NULL)
  data.table(tream_site = tr$site[i], tream_programme = tr$programme[i], biotime_site = k$site, biotime_study = k$programme, km = d[d <= 5], t_first = tr$first_year[i], t_last = tr$last_year[i]) }))
if (nrow(near)) { yb <- sy[, .(b_first = min(year), b_last = max(year)), by = site]; near <- merge(near, yb, by.x = "biotime_site", by.y = "site"); near <- merge(near, unique(sy[, .(site, taxon_group)]), by.x = "biotime_site", by.y = "site")
  near[, same_taxon_group := taxon_group %in% INVERT]; near[, year_overlap := pmax(0, pmin(t_last, b_last) - pmax(t_first, b_first) + 1)] } else near <- data.table()
fwrite(near, file.path(RES, "biotime_vs_tream_candidate_pairs_within_5km.csv"))
dupB <- if (nrow(near)) unique(near[km <= RULES$duplicate_site_km & year_overlap > 0 & same_taxon_group, biotime_site]) else character()
note("check", "BioTIME sites within 100 m of a TREAM site, overlapping years, different taxonomic group (kept)", if (nrow(near)) uniqueN(near[km <= RULES$duplicate_site_km & year_overlap > 0 & !same_taxon_group, biotime_site]) else 0L)
note("exclude", "BioTIME invertebrate sites within 100 m of a TREAM site with overlapping years (TREAM kept)", length(dupB))
nstudy_t <- if (nrow(near)) near[, .(pairs_within_5km = .N, within_100m = sum(km <= 0.1 & year_overlap > 0), within_100m_same_group = sum(km <= 0.1 & year_overlap > 0 & same_taxon_group)), by = biotime_study] else data.table(); fwrite(nstudy_t, file.path(RES, "biotime_studies_near_tream.csv"))
# --- overlap among BioTIME studies: identical coordinates, same taxonomic group, different studies, overlapping years
ss <- unique(sy[, .(site, programme, taxon_group, key = paste(sub("^[0-9]+_", "", site), taxon_group))]); ss <- merge(ss, sy[, .(first = min(year), last = max(year)), by = site], by = "site")
sh <- ss[, if (uniqueN(programme) > 1L) .SD, by = key]
pairs_b <- if (nrow(sh)) sh[, { p <- combn(seq_len(.N), 2); data.table(site_a = site[p[1, ]], study_a = programme[p[1, ]], site_b = site[p[2, ]], study_b = programme[p[2, ]], overlap_years = pmax(0, pmin(last[p[1, ]], last[p[2, ]]) - pmax(first[p[1, ]], first[p[2, ]]) + 1),
  years_a = last[p[1, ]] - first[p[1, ]] + 1, years_b = last[p[2, ]] - first[p[2, ]] + 1) }, by = key][study_a != study_b & overlap_years > 0] else data.table()
fwrite(pairs_b, file.path(RES, "biotime_within_biotime_shared_site_pairs.csv")); note("check", "pairs of sites with identical coordinates and taxonomic group in different BioTIME studies and overlapping years", nrow(pairs_b))
dropB <- if (nrow(pairs_b)) unique(pairs_b[, .(drop = if (years_a >= years_b) site_b else site_a), by = .(site_a, site_b)]$drop) else character(); note("exclude", "BioTIME sites that duplicate a site of another BioTIME study (the longer record is kept)", length(dropB))
excl <- unique(c(dupB, dropB)); sy <- sy[!site %in% excl]; cm <- cm[!site %in% excl]; note("keep", "site-years after removing overlaps", nrow(sy)); note("keep", "sites after removing overlaps", uniqueN(sy$site)); note("keep", "studies after removing overlaps", uniqueN(sy$programme))
fwrite(sy[, .(site, programme, year, events, month_ref, months_missing, taxa, abundance, abundance_available, lon, lat, taxon_group)], file.path(PREP, "biotime_site_years.csv")); fwrite(cm[, .(site, programme, year, taxon, abundance)], file.path(PREP, "biotime_community_finest_long.csv.gz"))
fwrite(unique(sy[, .(site, programme, lon, lat, taxon_group)]), file.path(PREP, "biotime_sites.csv")); fwrite(rbindlist(log), file.path(RES, "biotime_preparation_log.csv")); fwrite(above, file.path(RES, "biotime_share_above_genus_by_study.csv"))
cat("BioTIME prepared:", uniqueN(sy$programme), "studies,", uniqueN(sy$site), "sites,", nrow(sy), "site-years\n"); print(rbindlist(log))
# --- extraction scope: site-years inside the years of the land-cover maps, in studies with at least one pair of sites sampled in two common years inside those years (the rest cannot give order-2 transitions)
w <- sy[year >= RULES$esacci_first & year <= RULES$esacci_last]
okst <- w[, { mm <- unclass(table(factor(site, unique(site)), factor(year))) > 0; cp <- tcrossprod(mm * 1); diag(cp) <- 0; .(ok = max(cp) >= 2) }, by = programme][ok == TRUE, programme]
fwrite(w[programme %in% okst, .(site, programme, year)], file.path(PREP, "biotime_extraction_scope.csv")); cat("extraction scope:", length(okst), "studies,", w[programme %in% okst, uniqueN(site)], "sites,", w[programme %in% okst, .N], "site-years\n")
