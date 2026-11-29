# Reproduce the empirical Whittaker mandala from the authors' processed tables (all 525 regions), then check that the community
# matrices rebuilt from the compilation repositories give the same local and regional richness changes for the regions they share.
# Convention of the original: duration dt = t2 - t1 + 1; local effect = mean over sites of log(S_end/S_start)/dt; regional effect = median over
# jackknife replicates of log(gamma_end/gamma_start)/dt (regional_jknife_LRR$ES_gamma). Categories as in Fig2-1-wrangle.R (observed values).
suppressMessages({library(dplyr); library(data.table); library(lme4)}); D <- Sys.getenv("ST12_DIR"); out <- "docs/experimental/spatiotemporal/phase12_blowes_benchmark/results/"
e <- new.env(); load(file.path(D, "WBC/analysis/01-processed-data/allLRR_meta-new.Rdata"), e); load(file.path(D, "WBC/analysis/01-processed-data/all_meta-new.Rdata"), e)
loc <- e$local_LRR %>% group_by(regional_level) %>% summarise(local_mu = mean(ES), local_n = n(), .groups = "drop")
reg <- e$regional_jknife_LRR %>% group_by(regional_level) %>% summarise(regional_mu = median(ES_gamma), .groups = "drop")
pub <- e$regional_LRR %>% select(regional_level, database, sample_type, taxon_mod, realm, dt, t1, t2, S_historical, S_modern, gamma_LR) %>% inner_join(loc, "regional_level") %>% inner_join(reg, "regional_level") %>%
  mutate(pattern = case_when(regional_mu > local_mu ~ "differentiation", regional_mu < local_mu ~ "homogenisation", TRUE ~ "no change in beta"),
         concept = case_when(pattern == "differentiation" & regional_mu > 0 & local_mu > 0 ~ "Gain low occupancy", pattern == "differentiation" & regional_mu > 0 & local_mu < 0 ~ "Low occupancy replace high",
           pattern == "differentiation" & regional_mu < 0 & local_mu < 0 ~ "Lose high occupancy", pattern == "homogenisation" & regional_mu > 0 & local_mu > 0 ~ "Gain high occupancy",
           pattern == "homogenisation" & regional_mu < 0 & local_mu > 0 ~ "High occupancy replace low", pattern == "homogenisation" & regional_mu < 0 & local_mu < 0 ~ "Lose low occupancy"))
fwrite(pub, paste0(out, "published_regions_mandala.csv"))
cnt <- function(x, g) x %>% count(across(all_of(g))) %>% mutate(share = n / sum(n)); print(cnt(pub, "pattern")); print(cnt(pub, "concept")); print(cnt(pub, c("sample_type", "pattern")))
fwrite(bind_rows(cnt(pub, "pattern") %>% mutate(group = "all"), cnt(pub %>% filter(!is.na(sample_type)), c("sample_type", "pattern")) %>% mutate(group = sample_type) %>% select(-sample_type)), paste0(out, "mandala_counts_published.csv"))
# approximate the authors' hierarchical overall means (their brms fits are not archived): random-intercept normal models of the per-year effects
lm1 <- lmer(ES ~ 1 + (1 | regional_level), data = e$local_LRR %>% filter(is.finite(ES))); jk <- e$regional_jknife_LRR %>% group_by(regional_level) %>% summarise(ES_gamma = median(ES_gamma), .groups = "drop")
lm2 <- lm(ES_gamma ~ 1, jk); ci <- function(m) { b <- fixef(m)[1]; s <- sqrt(vcov(m)[1, 1]); c(est = unname(b), lo = unname(b - 1.645 * s), hi = unname(b + 1.645 * s)) }
fwrite(rbind(data.frame(scale = "local", t(ci(lm1))), data.frame(scale = "regional", est = coef(lm2), lo = confint(lm2, level = .9)[1], hi = confint(lm2, level = .9)[2])), paste0(out, "overall_means_approx.csv"))
# check the rebuild against the published regional table
mine <- fread(paste0(out, "region_endpoints.csv")); mine$k <- paste(mine$gamma_start, mine$gamma_end, mine$t_start, mine$t_end); pub$k <- paste(pub$S_historical, pub$S_modern, pub$t1, pub$t2)
j <- inner_join(mine, pub %>% select(k, regional_level, local_mu, regional_mu, local_n), by = "k", relationship = "many-to-many", suffix = c("", "_pub")) %>% filter(sites == local_n)
cat("matched regions with the same number of sites:", nrow(j), "\n"); cat("max |local ES difference| (mean-log, rebuild vs published):", max(abs(j$r_alpha_site - j$local_mu)), "\n")
cat("regional ES difference (point estimate vs jackknife median) : correlation", cor(j$r_gamma, j$regional_mu), " median abs diff", median(abs(j$r_gamma - j$regional_mu)), "\n")
fwrite(j %>% select(regional_level, regional_level_pub, sites, dt, r_alpha_site, local_mu, r_gamma, regional_mu), paste0(out, "rebuild_vs_published.csv"))
