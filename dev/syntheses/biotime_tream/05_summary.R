# Preparation summary for both datasets: monitoring coverage, sampling consistency, predictor availability and missing values, eligible metacommunities, and a check of our TerraClimate extraction against the values published with TREAM.
# Eligible metacommunity = a programme (TREAM) or study (BioTIME) with at least one pair of sites that both have all four predictors in two common years (needed for order-2 combinations at two dates). No minimum number of sites is applied.
source("dev/syntheses/biotime_tream/00_common.R")
meta <- fread(file.path(BIOTIME_DIR, "biotime_v2_metadata_2025.csv"), encoding = "Latin-1")[, .(programme = as.character(STUDY_ID), realm = REALM, taxa_group = TAXA)]
build <- function(tag) {
  sy <- fread(file.path(PREP, paste0(tag, "_site_years.csv"))); sy[, programme := as.character(programme)]; sy[, site := as.character(site)]
  tc <- file.path(PREP, paste0(tag, "_terraclimate.csv")); lc <- file.path(PREP, paste0(tag, "_landcover.csv"))
  if (file.exists(tc)) { x <- fread(tc)[, .(site = as.character(site), year, temperature_max, precipitation)]; sy <- merge(sy, unique(x), by = c("site", "year"), all.x = TRUE) } else sy[, `:=`(temperature_max = NA_real_, precipitation = NA_real_)]
  if (file.exists(lc)) { x <- fread(lc)[, .(site = as.character(site), year, agriculture_cover, urban_cover)]; sy <- merge(sy, unique(x), by = c("site", "year"), all.x = TRUE) } else sy[, `:=`(agriculture_cover = NA_real_, urban_cover = NA_real_)]
  sy[, in_landcover_years := year >= RULES$esacci_first & year <= RULES$esacci_last]; sy[, complete := !is.na(temperature_max) & !is.na(precipitation) & !is.na(agriculture_cover) & !is.na(urban_cover)]
  sy[, dataset := tag]; sy }
sy <- rbindlist(list(build("tream"), build("biotime")), fill = TRUE); sy <- merge(sy, meta, by = "programme", all.x = TRUE); sy[dataset == "tream", `:=`(realm = "Freshwater", taxa_group = "Invertebrates")]
# --- coverage and sampling consistency per programme
cov <- sy[, .(sites = uniqueN(site), site_years = .N, first_year = min(year), last_year = max(year), years_sampled = uniqueN(year), taxa_median = as.numeric(median(taxa)), realm = first(realm), taxa_group = first(taxa_group)), by = .(dataset, programme)]
sc <- sy[, .(years = uniqueN(year), any_gap = (max(year) - min(year) + 1L) > .N, month_range = if (all(is.na(month_ref))) NA_real_ else as.numeric(diff(range(month_ref, na.rm = TRUE)))), by = .(dataset, programme, site)]
cons <- sc[, .(median_years_per_site = as.numeric(median(years)), share_sites_with_gaps = mean(any_gap), median_within_site_month_range = as.numeric(median(month_range, na.rm = TRUE))), by = .(dataset, programme)]
ev <- sy[, .(share_site_years_several_events = mean(events > 1), median_events = as.numeric(median(events)), share_month_missing = mean(is.na(month_ref))), by = .(dataset, programme)]
cov <- Reduce(function(a, b) merge(a, b, by = c("dataset", "programme")), list(cov, cons, ev)); fwrite(cov[order(dataset, -sites)], file.path(RES, "coverage_and_sampling_consistency_by_programme.csv"))
# --- predictor availability and missing values (inside the map years, where all four can exist)
av <- sy[, .(site_years = .N, in_landcover_years = sum(in_landcover_years), temperature_max = sum(!is.na(temperature_max)), precipitation = sum(!is.na(precipitation)), agriculture_cover = sum(!is.na(agriculture_cover)), urban_cover = sum(!is.na(urban_cover)), all_four = sum(complete)), by = .(dataset, programme)]
for (v in c("temperature_max", "precipitation", "agriculture_cover", "urban_cover", "all_four")) av[, (paste0("share_", v)) := get(v) / site_years]; fwrite(av, file.path(RES, "predictor_availability_by_programme.csv"))
miss <- rbindlist(lapply(c("tream", "biotime"), function(d) { z <- sy[dataset == d]; w <- z[in_landcover_years == TRUE]; data.table(dataset = d, site_years = nrow(z), site_years_outside_map_years = nrow(z) - nrow(w),
  missing_temperature_max_inside = sum(is.na(w$temperature_max)), missing_precipitation_inside = sum(is.na(w$precipitation)), missing_agriculture_inside = sum(is.na(w$agriculture_cover)), missing_urban_inside = sum(is.na(w$urban_cover)), complete_inside = sum(w$complete), share_complete_inside = mean(w$complete)) }))
fwrite(miss, file.path(RES, "predictor_missing_values_by_dataset.csv"))
stats <- sy[complete == TRUE, .(n = .N, temperature_max_mean = mean(temperature_max), temperature_max_range = paste(round(range(temperature_max), 1), collapse = " to "), precipitation_median = median(precipitation), precipitation_range = paste(round(range(precipitation)), collapse = " to "),
  agriculture_median = median(agriculture_cover), urban_median = median(urban_cover)), by = dataset]; fwrite(stats, file.path(RES, "predictor_value_ranges.csv"))
# --- eligible metacommunities
elig <- sy[complete == TRUE, { mm <- unclass(table(factor(site, unique(site)), factor(year))) > 0; cp <- tcrossprod(mm * 1); diag(cp) <- 0; .(sites_complete = nrow(mm), site_years_complete = sum(mm), max_common_years_of_a_site_pair = max(cp), eligible = max(cp) >= 2) }, by = .(dataset, programme)]
elig <- merge(unique(cov[, .(dataset, programme, realm, taxa_group, sites)]), elig, by = c("dataset", "programme"), all.x = TRUE); elig[is.na(eligible), `:=`(eligible = FALSE, sites_complete = 0L, site_years_complete = 0L, max_common_years_of_a_site_pair = 0)]
fwrite(elig[order(dataset, programme)], file.path(RES, "eligible_metacommunities.csv"))
tot <- rbindlist(list(
  elig[, .(item = "programmes or studies retained after preparation", value = .N), by = dataset], elig[, .(item = "eligible metacommunities (a site pair with all four predictors in two common years)", value = sum(eligible)), by = dataset],
  elig[eligible == TRUE, .(item = "sites in eligible metacommunities", value = sum(sites_complete)), by = dataset], elig[eligible == TRUE, .(item = "site-years with all four predictors in eligible metacommunities", value = sum(site_years_complete)), by = dataset],
  cov[, .(item = "sites retained", value = sum(sites)), by = dataset], cov[, .(item = "site-years retained", value = sum(site_years)), by = dataset]))
tot <- dcast(tot, item ~ dataset, value.var = "value"); tot[, both := tream + biotime]; fwrite(tot, file.path(RES, "synthesis_totals.csv")); print(tot); print(miss); print(stats)
fwrite(elig[eligible == TRUE, .(metacommunities = .N, sites = sum(sites_complete)), by = .(dataset, realm, taxa_group)][order(dataset, -metacommunities)], file.path(RES, "eligible_metacommunities_by_realm_and_taxon.csv"))
# --- check of our TerraClimate extraction against the 12-month values published with TREAM (not used in the synthesis)
w <- fread(file.path(TREAM_DIR, "TREAM_siteYearLevel.csv"), encoding = "Latin-1", select = c("site_id", "year", "tmax_C_12moPrior", "ppt_mm_12moPrior")); w[, site := as.character(site_id)]; w <- unique(w[, .(site, year, welti_tmax = tmax_C_12moPrior, welti_ppt = ppt_mm_12moPrior)])
z <- merge(sy[dataset == "tream" & !is.na(temperature_max), .(site, year, temperature_max, precipitation)], w, by = c("site", "year"))
if (nrow(z)) { chk <- data.table(n_site_years = nrow(z), tmax_correlation = cor(z$temperature_max, z$welti_tmax, use = "complete"), tmax_mean_difference = mean(z$temperature_max - z$welti_tmax, na.rm = TRUE), ppt_correlation = cor(z$precipitation, z$welti_ppt, use = "complete"), ppt_median_ratio = median(z$precipitation / z$welti_ppt, na.rm = TRUE)); fwrite(chk, file.path(RES, "tream_terraclimate_check_against_published_values.csv")); print(chk) }
