# Final analysis tables. Decision of 2 December 2026: a site-year without temperature, precipitation or land cover is deleted, a site left with no site-years is deleted,
# and a programme or study is kept only if it can still give order-2 transitions (at least one pair of sites sampled in two common years).
source("dev/syntheses/biotime_tream/00_common.R")
log <- list(); note <- function(d, what, n) log[[length(log) + 1L]] <<- data.table(dataset = d, what = what, n = n)
for (tag in c("tream", "biotime")) {
  sy <- fread(file.path(PREP, paste0(tag, "_site_years.csv"))); sy[, `:=`(site = as.character(site), programme = as.character(programme))]
  tc <- fread(file.path(PREP, paste0(tag, "_terraclimate.csv")))[, .(site = as.character(site), year, temperature_max, precipitation)]; lc <- fread(file.path(PREP, paste0(tag, "_landcover.csv")))[, .(site = as.character(site), year, agriculture_cover, urban_cover)]
  sy <- merge(merge(sy, unique(tc), by = c("site", "year"), all.x = TRUE), unique(lc), by = c("site", "year"), all.x = TRUE)
  note(tag, "site-years before", nrow(sy)); note(tag, "sites before", uniqueN(sy$site)); note(tag, "programmes or studies before", uniqueN(sy$programme))
  ok <- !is.na(sy$temperature_max) & !is.na(sy$precipitation) & !is.na(sy$agriculture_cover) & !is.na(sy$urban_cover)
  note(tag, "site-years deleted: no temperature or precipitation", sum(is.na(sy$temperature_max) | is.na(sy$precipitation))); note(tag, "site-years deleted: no land cover (outside 1992-2020 or not extracted)", sum(is.na(sy$agriculture_cover) | is.na(sy$urban_cover)))
  gone_sites <- setdiff(unique(sy$site), unique(sy$site[ok])); note(tag, "sites deleted: no site-year with all four predictors", length(gone_sites)); sy <- sy[ok]
  el <- sy[, { mm <- unclass(table(factor(site, unique(site)), factor(year))) > 0; cp <- tcrossprod(mm * 1); diag(cp) <- 0; .(ok = max(cp) >= 2) }, by = programme]
  note(tag, "programmes or studies deleted: no pair of sites with two common years left", sum(!el$ok)); sy <- sy[programme %in% el[ok == TRUE, programme]]
  note(tag, "site-years final", nrow(sy)); note(tag, "sites final", uniqueN(sy$site)); note(tag, "programmes or studies final", uniqueN(sy$programme))
  fwrite(sy, file.path(PREP, paste0(tag, "_site_years_final.csv")))
  cm <- fread(file.path(PREP, paste0(tag, "_community_finest_long.csv.gz"))); cm[, site := as.character(site)]; cm <- cm[paste(site, year) %in% sy[, paste(site, year)]]
  fwrite(cm, file.path(PREP, paste0(tag, "_community_final_long.csv.gz"))); note(tag, "taxon records in the final community table", nrow(cm))
}
log <- rbindlist(log); fwrite(log, file.path(RES, "final_tables_log.csv")); print(dcast(log, what ~ dataset, value.var = "n"))
