# Port of the authors' site and year selection for resurvey and checklist data (WhittakerBetaChange/data-wrangle/01-resurvey-checklist-wrangle/01a-select-sites-two-time-points.R).
# Changes: Dropbox paths removed, plots and visual-inspection files removed. The selection logic is unchanged.
st12_select_resurvey <- function(dat) {
  suppressMessages({library(dplyr); library(tidyr)})
  dat_rs <- dat %>% unite(regional_level, c(dataset_id, regional), remove = FALSE)
  rs_loc <- dat_rs %>% distinct(dataset_id, regional, local, year) %>% group_by(dataset_id, regional, year) %>% mutate(n_loc = n_distinct(local)) %>% ungroup() %>%
    filter(n_loc >= 4) %>% unite(regional_level, c(dataset_id, regional), remove = FALSE)
  meta_year <- rs_loc %>% group_by(regional_level, year) %>% summarise(n_loc = n_distinct(local), .groups = "drop_last") %>% group_by(regional_level) %>%
    mutate(total_loc = sum(n_loc), mean_loc = round(mean(n_loc), 1), min_loc = min(n_loc), max_loc = max(n_loc), n_years = n_distinct(year, na.rm = TRUE), duration = max(year) - min(year) + 1) %>% ungroup() %>%
    filter(n_years >= 2 & duration >= 10)
  meta_new <- meta_year %>% select(-c(year, n_loc)) %>% distinct()
  rs_4loc_10yr <- rs_loc %>% unite(col = rl_year, c(regional_level, year), remove = FALSE) %>% filter(rl_year %in% (meta_year %>% unite(col = rl_year, c(regional_level, year)) %>% pull(rl_year))) %>% select(-rl_year)
  keep <- list(); yrs <- list()
  for (i in seq_len(nrow(meta_new))) {
    region <- rs_4loc_10yr %>% filter(regional_level == meta_new$regional_level[i])
    year_loc <- as.matrix(xtabs(~ year + local, data = region[, c("year", "local")], sparse = TRUE))
    loc_dat <- data.frame(loc_plot = colnames(year_loc), p_years = colMeans(year_loc > 0), mean_loc = colMeans(year_loc)) %>% mutate(p_loc = round(mean_loc / sum(mean_loc), 3))
    co_loc <- as.matrix(vegan::designdist(year_loc, method = "J", terms = "minimum"))
    max_co_loc <- reshape2::melt(co_loc) %>% as_tibble() %>% setNames(c("year1", "year2", "n_loc")) %>% mutate(year1 = as.numeric(year1), year2 = as.numeric(year2), duration = year2 - year1 + 1) %>% filter(duration > 9 & n_loc > 3)
    if (nrow(max_co_loc) == 0) next
    prop <- meta_new %>% filter(regional_level == meta_new$regional_level[i]) %>% mutate(prop = case_when(mean_loc > 20 ~ 0.5, mean_loc < 20 ~ 0.9),
      prop = case_when(regional_level %in% c("countryside_survey_plants_2017_England", "countryside_survey_plants_2017_Scotland", "countryside_survey_plants_2017_Wales") ~ 0.25, TRUE ~ as.numeric(prop))) %>% pull(prop)
    max_co_loc <- filter(max_co_loc, n_loc >= prop * max(n_loc)); max_co_loc <- filter(max_co_loc, duration == max(duration)); max_co_loc <- filter(max_co_loc, n_loc == max(n_loc))
    if (nrow(max_co_loc) > 1) max_co_loc <- max_co_loc %>% slice(nrow(max_co_loc))
    loc_year1 <- year_loc[rownames(year_loc) %in% unlist(max_co_loc[1, 1]), ]; loc_year2 <- year_loc[rownames(year_loc) %in% unlist(max_co_loc[1, 2]), ]
    cell_shared <- loc_year1 > 0 & loc_year2 > 0; year_loc <- year_loc[, cell_shared, drop = FALSE]
    keep[[length(keep) + 1]] <- region %>% filter(local %in% colnames(year_loc) & year %in% rownames(year_loc))
    yrs[[length(yrs) + 1]] <- bind_cols(regional_level = meta_new$regional_level[i], max_co_loc)
  }
  rs4 <- bind_rows(keep) %>% group_by(regional_level, year) %>% mutate(n_loc = n_distinct(local)) %>% filter(n_loc >= 4) %>% group_by(regional_level) %>%
    mutate(n_years = n_distinct(year, na.rm = TRUE), duration = max(year) - min(year) + 1) %>% filter(n_years >= 2 & duration >= 10) %>% ungroup() %>% select(-c(n_loc, n_years, duration))
  rs_filtered <- rs4 %>% inner_join(dat_rs, by = c("dataset_id", "regional_level", "regional", "year", "local"))
  list(data = rs_filtered, years = bind_rows(yrs))
}
st12_select_checklist <- function(cl) {
  suppressMessages({library(dplyr); library(tidyr)})
  cl <- cl %>% unite(regional_level, c(dataset_id, regional), remove = FALSE) %>% group_by(regional_level) %>%
    mutate(fyear = case_when(year == min(year) ~ "first", year == max(year) ~ "last", TRUE ~ "intermediate")) %>% ungroup()
  cl <- cl %>% group_by(regional_level) %>% mutate(n_site = n_distinct(local)) %>% filter(n_site >= 4) %>% ungroup()
  r1 <- anti_join(cl %>% filter(fyear == "first") %>% distinct(regional_level, local), cl %>% filter(fyear == "last") %>% distinct(regional_level, local)) %>% unite(reg_loc, c(regional_level, local))
  r2 <- anti_join(cl %>% filter(fyear == "last") %>% distinct(regional_level, local), cl %>% filter(fyear == "first") %>% distinct(regional_level, local)) %>% unite(reg_loc, c(regional_level, local))
  cl %>% unite(reg_loc, c(regional_level, local), remove = FALSE) %>% filter(!reg_loc %in% r1$reg_loc) %>% filter(!reg_loc %in% r2$reg_loc) %>% select(-reg_loc)
}
