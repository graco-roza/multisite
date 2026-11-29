# (1) Representative agreement and disagreement cases chosen by a fixed rule (not by how well they suit the model): for each type the region nearest the median
# size of the disagreement, the largest, and one drawn with a fixed seed; plus agreement cases. (2) Abundance regions: the original richness / Simpson analyses from the
# processed tables, and relative-abundance zeta versus incidence zeta on the same regions.
source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R"); suppressMessages({library(data.table); library(dplyr)})
source("docs/experimental/spatiotemporal/phase12_blowes_benchmark/R/zeta12.R"); D <- Sys.getenv("ST12_DIR"); out <- "docs/experimental/spatiotemporal/phase12_blowes_benchmark/results/"; set.seed(121)
a <- fread(paste0(out, "region_comparison.csv")); dg <- fread(paste0(out, "disagreement_regions.csv")); mats <- st12_region_mats(readRDS(file.path(D, "homog_endpoints.rds")))
a2 <- a[matched == TRUE & q == 2]; a2[, gap := abs(scale(est_r_beta)[, 1] - scale(dD_year)[, 1])]
pick <- function(d, lab) { if (nrow(d) == 0) return(NULL); d <- d[order(gap)]; ix <- unique(c(ceiling(nrow(d) / 2), nrow(d), sample.int(nrow(d), 1))); data.table(case_type = lab, d[ix, .(regional_level)]) }
cs <- rbind(pick(a2[regional_level %in% dg[type == "Whittaker homogenisation, pairwise zeta differentiation"]$regional_level], "Whittaker homogenisation, zeta differentiation"),
  pick(a2[regional_level %in% dg[type == "Whittaker differentiation, pairwise zeta homogenisation"]$regional_level], "Whittaker differentiation, zeta homogenisation"),
  pick(a2[regional_level %in% dg[type == "Whittaker stable, pairwise zeta changes clearly"]$regional_level], "Whittaker stable, zeta changes"),
  pick(a2[cls_W == "homogenisation" & cls_Z == "homogenisation"], "Both homogenisation"), pick(a2[cls_W == "differentiation" & cls_Z == "differentiation"], "Both differentiation"))
cs <- unique(cs, by = "regional_level")
cls3 <- function(p) cut(p, c(-.001, 1 / 3, 2 / 3, 1.001), c("low occupancy", "mid occupancy", "high occupancy"))
occ <- list(); info <- list()
for (i in seq_len(nrow(cs))) { nm <- cs$regional_level[i]; m <- mats[[nm]]; n <- nrow(m$X0); k0 <- colSums(m$X0 > 0); k1 <- colSums(m$X1 > 0); keep <- k0 > 0 | k1 > 0
  d <- data.table(case = nm, species = colnames(m$X0)[keep], k0 = k0[keep], k1 = k1[keep], n = n); d[, `:=`(cls0 = cls3(k0 / n), cls1 = cls3(k1 / n), delta = k1 - k0)]; occ[[i]] <- d
  r <- a[regional_level == nm & q == 2]; z <- a[regional_level == nm]
  info[[i]] <- data.table(case_type = cs$case_type[i], regional_level = nm, sites = n, dt = r$dt, alpha0 = r$alpha0, alpha1 = r$alpha1, gamma0 = r$gamma_start, gamma1 = r$gamma_end, Z0_q2 = r$Z0, Z1_q2 = r$Z1, D0_q2 = r$D0, D1_q2 = r$D1,
    r_beta = r$est_r_beta, se_r_beta = r$se_r_beta, dD_year_q2 = r$dD_year, se_dD_q2 = r$se_dD, loss_hom = r$loss_hom, gain_hom = r$gain_hom, loss_dif = r$loss_dif, gain_dif = r$gain_dif, dD_year_q6 = z[q == 6, dD_year], dD_year_q4 = z[q == 4, dD_year]) }
occ <- rbindlist(occ); info <- rbindlist(info); fwrite(info, paste0(out, "case_studies.csv")); fwrite(occ, paste0(out, "case_occupancy.csv"))
fwrite(occ[, .(species_lost_from_region = sum(k0 > 0 & k1 == 0), species_gained = sum(k0 == 0 & k1 > 0), net_site_occupancy_change = sum(delta)), .(case, class_at_start = cls0)], paste0(out, "case_occupancy_classes.csv")); print(info[, 1:8])
# abundance regions
e <- new.env(); load(file.path(D, "WBC/analysis/01-processed-data/allLRR_meta-new.Rdata"), e)
lo <- e$local_LRR %>% group_by(regional_level) %>% summarise(S = mean(ES, na.rm = TRUE), eH = mean(ES_eH, na.rm = TRUE), S_PIE = mean(ES_S_PIE, na.rm = TRUE), .groups = "drop")
rg <- e$regional_jknife_LRR %>% group_by(regional_level) %>% summarise(gS = median(ES_gamma, na.rm = TRUE), geH = median(ES_gamma_eH, na.rm = TRUE), gS_PIE = median(ES_gamma_S_PIE, na.rm = TRUE), .groups = "drop")
ab <- inner_join(lo, rg, "regional_level") %>% filter(is.finite(eH), is.finite(geH), is.finite(S_PIE), is.finite(gS_PIE))
tabc <- function(x, y) c(n = length(x), homogenisation = sum(y < x), differentiation = sum(y > x), share_homog = mean(y < x), mean_local = mean(x), mean_regional = mean(y))
orig <- rbind(data.frame(index = "richness (S)", t(tabc(ab$S, ab$gS))), data.frame(index = "Hill 1 (exp Shannon)", t(tabc(ab$eH, ab$geH))), data.frame(index = "Simpson effective number (S_PIE)", t(tabc(ab$S_PIE, ab$gS_PIE))))
fwrite(orig, paste0(out, "abundance_original_indices.csv")); print(orig)
rel <- a[matched == TRUE & abundance_region == TRUE]; zt <- fread(paste0(out, "region_zeta.csv")); r <- zt[metric == "relative"]; r[, dD_year := (D1 - D0) / dt]
inc <- zt[metric == "incidence", .(regional_level, q, dI = (D1 - D0) / dt, DI0 = D0, HI = H / dt, FI = F / dt)]; cmp <- merge(r, inc, by = c("regional_level", "q")); cmp <- cmp[regional_level %in% rel$regional_level]
sm <- cmp[, .(regions = .N, share_homog_abundance = mean(dD_year < 0), share_homog_incidence = mean(dI < 0), mean_dD_abundance = mean(dD_year), mean_dD_incidence = mean(dI), spearman = cor(dD_year, dI, method = "spearman"), direction_agreement = mean(sign(dD_year) == sign(dI)),
  gross_hom_abundance = mean(H / dt), gross_dif_abundance = mean(F / dt), gross_hom_incidence = mean(HI), gross_dif_incidence = mean(FI), loss_hom_ab = mean(loss_hom / dt), gain_hom_ab = mean(gain_hom / dt), loss_dif_ab = mean(loss_dif / dt), gain_dif_ab = mean(gain_dif / dt)), by = q]
fwrite(sm, paste0(out, "abundance_vs_incidence.csv")); fwrite(cmp[, .(regional_level, q, dD_abundance = dD_year, dD_incidence = dI)], paste0(out, "abundance_vs_incidence_regions.csv")); options(width = 200, digits = 3); print(sm)
