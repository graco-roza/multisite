# Rebuild the two-time-point resurvey and checklist communities of the 'Homogenisation' database from the compilation repositories,
# using the authors' selection code (R/select.R), then compute local and regional richness at the two endpoints.
suppressMessages({library(dplyr); library(tidyr); library(data.table)}); source("docs/experimental/spatiotemporal/phase12_blowes_benchmark/R/select.R")
D <- Sys.getenv("ST12_DIR"); out <- "docs/experimental/spatiotemporal/phase12_blowes_benchmark/results/"
ms <- as_tibble(readRDS(file.path(D, "MS/data/communities_standardised.rds"))) %>% mutate(across(where(is.factor), as.character))
cc <- as_tibble(readRDS(file.path(D, "CC/data/communities.rds"))) %>% mutate(metric = "pa", unit = "pa") %>% mutate(across(where(is.factor), as.character))
cat("metacommunity_surveys regions:", n_distinct(ms$dataset_id, ms$regional), " checklist regions:", n_distinct(cc$dataset_id, cc$regional), "\n")
rs <- st12_select_resurvey(ms %>% mutate(year = as.integer(year))); cl <- st12_select_checklist(cc)
cat("resurvey regions after selection:", n_distinct(rs$data$regional_level), " checklist regions:", n_distinct(cl$regional_level), "\n")
rs_years <- rs$years %>% mutate(year1 = as.integer(year1), year2 = as.integer(year2))
# endpoints exactly as in 03_standardise-effort-calculate-LR.R
rsd <- rs$data %>% unite(region_yr, c(regional_level, year), remove = FALSE) %>% filter(region_yr %in% paste(rs_years$regional_level, rs_years$year1, sep = "_") | region_yr %in% paste(rs_years$regional_level, rs_years$year2, sep = "_")) %>% select(-region_yr)
ends <- bind_rows(cl %>% mutate(checklist = TRUE), rsd %>% mutate(checklist = FALSE)) %>% group_by(dataset_id, regional_level, local) %>% mutate(fyear = case_when(year == min(year) ~ "start", year == max(year) ~ "end", TRUE ~ "intermediate")) %>% ungroup() %>% filter(fyear %in% c("start", "end"))
ends <- ends %>% filter(value > 0 | metric == "pa")
saveRDS(ends, file.path(D, "homog_endpoints.rds"))
alpha <- ends %>% group_by(dataset_id, regional_level, regional, local, fyear, year, checklist) %>% summarise(S = n_distinct(species), .groups = "drop")
wide <- alpha %>% select(-year) %>% pivot_wider(names_from = fyear, values_from = S, names_prefix = "S_") %>% filter(!is.na(S_start) & !is.na(S_end))
yr <- ends %>% group_by(regional_level) %>% summarise(t_start = min(year[fyear == "start"]), t_end = max(year[fyear == "end"]), n_start_years = n_distinct(year[fyear == "start"]), n_end_years = n_distinct(year[fyear == "end"]), .groups = "drop")
gam <- ends %>% inner_join(wide %>% select(regional_level, local), by = c("regional_level", "local")) %>% group_by(regional_level, fyear) %>% summarise(gamma = n_distinct(species), .groups = "drop") %>% pivot_wider(names_from = fyear, values_from = gamma, names_prefix = "gamma_")
reg <- wide %>% group_by(regional_level) %>% summarise(sites = n(), alpha0 = mean(S_start), alpha1 = mean(S_end), checklist = first(checklist), local_ES_mean_log = mean(log(S_end / S_start)), .groups = "drop") %>%
  inner_join(gam, by = "regional_level") %>% inner_join(yr, by = "regional_level") %>% mutate(dt = t_end - t_start + 1) %>% filter(sites >= 4 & dt >= 10)
reg <- reg %>% mutate(r_alpha = log(alpha1 / alpha0) / dt, r_alpha_site = local_ES_mean_log / dt, r_gamma = log(gamma_end / gamma_start) / dt, r_beta = r_gamma - r_alpha)
fwrite(reg, paste0(out, "region_endpoints.csv")); cat("regions:", nrow(reg), " (resurvey", sum(!reg$checklist), "checklist", sum(reg$checklist), ")\n")
# compare with the authors' processed regional table (gamma richness at the two endpoints and years)
e <- new.env(); load(file.path(D, "WBC/analysis/01-processed-data/allLRR_meta-new.Rdata"), e); pub <- e$regional_LRR %>% filter(database == "Homogenisation")
key <- function(S0, S1, t1, t2) paste(S0, S1, t1, t2); m <- reg %>% mutate(k = key(gamma_start, gamma_end, t_start, t_end)); p <- pub %>% mutate(k = key(S_historical, S_modern, t1, t2))
cat("published Homogenisation regions:", nrow(pub), " rebuilt:", nrow(reg), "\n"); cat("rebuilt regions matching a published region on (gamma0, gamma1, year0, year1):", sum(m$k %in% p$k), "\n"); cat("published regions found in the rebuild:", sum(p$k %in% m$k), "\n")
fwrite(data.frame(published = nrow(pub), rebuilt = nrow(reg), rebuilt_matching = sum(m$k %in% p$k), published_found = sum(p$k %in% m$k), published_resurvey = sum(pub$sample_type == "resurvey"), published_checklist = sum(pub$sample_type == "checklist")), paste0(out, "selection_match.csv"))
