# Monitoring coverage, sampling consistency, projected predictor availability and eligible metacommunities for the prepared TREAM data.
source("dev/syntheses/biotime_tream/00_common.R")
sy <- fread(file.path(PREP, "tream_site_years.csv")); st <- fread(file.path(PREP, "tream_sites.csv"))[is.na(excluded) | excluded == ""]
cov <- sy[, .(sites = uniqueN(site), site_years = .N, first_year = min(year), last_year = max(year), years_sampled = uniqueN(year), taxa_median = as.numeric(median(taxa)), abundance_median = as.numeric(median(abundance))), by = programme]
cty <- st[, .(country = paste(unique(country), collapse = "/")), by = programme]; cov <- merge(cty, cov, by = "programme")
sc <- sy[, .(site_years = .N, years = uniqueN(year), span = as.numeric(max(year) - min(year) + 1L), month_med = if (all(is.na(month_ref))) NA_real_ else as.numeric(median(month_ref, na.rm = TRUE)), month_range = if (all(is.na(month_ref))) NA_real_ else as.numeric(diff(range(month_ref, na.rm = TRUE))), any_gap = (max(year) - min(year) + 1L) > .N), by = .(programme, site)]
cons <- sc[, .(median_years_per_site = as.numeric(median(years)), share_sites_with_gaps = mean(any_gap), median_within_site_month_range = as.numeric(median(month_range, na.rm = TRUE)), share_sites_month_constant = mean(month_range == 0, na.rm = TRUE)), by = programme]
ev <- sy[, .(site_years_with_several_events = sum(events > 1), max_events = max(events), share_month_missing = mean(is.na(month_ref)), share_month_is_range = mean(month_range), month_ref_min = as.numeric(suppressWarnings(min(month_ref, na.rm = TRUE))), month_ref_max = as.numeric(suppressWarnings(max(month_ref, na.rm = TRUE)))), by = programme]
cov <- Reduce(function(a, b) merge(a, b, by = "programme"), list(cov, cons, ev)); fwrite(cov[order(-sites)], file.path(RES, "tream_monitoring_coverage_and_sampling_consistency.csv"))
# projected availability of the four predictors from the dataset years alone (nothing has been extracted yet)
tc0 <- RULES$terraclimate_first[1] * 12 + RULES$terraclimate_first[2]; tc1 <- RULES$terraclimate_last[1] * 12 + RULES$terraclimate_last[2]
sy[, ref_month := fifelse(is.na(month_ref), 12L, month_ref)]; sy[, ref_index := year * 12 + ref_month]
sy[, climate_window := (ref_index - RULES$climate_months) >= tc0 & (ref_index - 1) <= tc1]; sy[, landcover_year := year >= RULES$esacci_first & year <= RULES$esacci_last]
av <- sy[, .(site_years = .N, climate_possible = mean(climate_window), landcover_possible = mean(landcover_year), all_four_possible = mean(climate_window & landcover_year), month_fallback_used = mean(is.na(month_ref))), by = programme]
fwrite(av[order(programme)], file.path(RES, "tream_projected_predictor_availability.csv"))
# eligible metacommunities: at least one pair of sites sampled in two common years within the years for which all four predictors can exist
elig <- sy[climate_window & landcover_year, {
  m <- table(factor(site, unique(site)), factor(year)) > 0; mm <- unclass(m) * 1; cp <- tcrossprod(mm); diag(cp) <- 0
  .(sites_in_window = nrow(mm), years_in_window = ncol(mm), site_years_in_window = sum(mm), max_common_years_of_a_site_pair = max(cp), eligible = max(cp) >= 2) }, by = programme]
allp <- data.table(programme = unique(sy$programme)); elig <- merge(allp, elig, by = "programme", all.x = TRUE); elig[is.na(eligible), `:=`(eligible = FALSE, sites_in_window = 0L, years_in_window = 0L, site_years_in_window = 0L, max_common_years_of_a_site_pair = 0)]
fwrite(elig[order(programme)], file.path(RES, "tream_eligible_metacommunities_provisional.csv"))
tot <- data.table(item = c("programmes (metacommunities) retained", "sites retained", "site-years retained", "site-years with several sampling events", "site-years with month missing or a month range", "site-years inside the TerraClimate 12-month window", "site-years inside the ESA CCI land-cover years", "site-years with all four predictors possible",
  "programmes with a site pair sampled in two common years inside the predictor years (eligible, provisional)", "sites in eligible programmes (inside predictor years)"),
  value = c(uniqueN(sy$programme), uniqueN(sy$site), nrow(sy), sum(sy$events > 1), sum(is.na(sy$month_ref)), sum(sy$climate_window), sum(sy$landcover_year), sum(sy$climate_window & sy$landcover_year), sum(elig$eligible), sum(elig[eligible == TRUE, sites_in_window])))
fwrite(tot, file.path(RES, "tream_preparation_totals.csv")); print(tot); print(elig[eligible == FALSE]); print(cov[, .(programme, sites, first_year, last_year, share_month_missing, share_sites_with_gaps)][order(-share_month_missing)][1:8])
