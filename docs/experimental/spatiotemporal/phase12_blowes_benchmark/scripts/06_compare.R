# Compare zeta change with Whittaker change, classify with uncertainty and thresholds, synthesise over regions with study-level cluster bootstrap,
# tabulate the Tatsumi parts by mandala category, and flag disagreements. Region = analytical unit.
suppressMessages({library(data.table); library(dplyr)}); out <- "docs/experimental/spatiotemporal/phase12_blowes_benchmark/results/"; D <- Sys.getenv("ST12_DIR"); set.seed(120)
reg <- fread(paste0(out, "region_endpoints.csv")); zt <- fread(paste0(out, "region_zeta.csv")); un <- fread(paste0(out, "region_uncertainty.csv")); pub <- fread(paste0(out, "published_regions_mandala.csv"))
reg[, k := paste(gamma_start, gamma_end, t_start, t_end)]; pub[, k := paste(S_historical, S_modern, t1, t2)]; reg[, matched := k %in% pub$k]
ends <- readRDS(file.path(D, "homog_endpoints.rds")); ds <- unique(as.data.table(ends)[, .(regional_level, dataset_id, checklist)]); reg <- merge(reg, ds, by = "regional_level", suffixes = c("", "_e"))
# mandala category of each rebuilt region (observed values, as in the authors' wrangling)
reg[, pattern := fifelse(r_gamma > r_alpha_site, "differentiation", fifelse(r_gamma < r_alpha_site, "homogenisation", "no change"))]
reg[, concept := fcase(pattern == "differentiation" & r_gamma > 0 & r_alpha_site > 0, "Gain low occupancy", pattern == "differentiation" & r_gamma > 0 & r_alpha_site < 0, "Low occupancy replace high",
  pattern == "differentiation" & r_gamma < 0 & r_alpha_site < 0, "Lose high occupancy", pattern == "homogenisation" & r_gamma > 0 & r_alpha_site > 0, "Gain high occupancy",
  pattern == "homogenisation" & r_gamma < 0 & r_alpha_site > 0, "High occupancy replace low", pattern == "homogenisation" & r_gamma < 0 & r_alpha_site < 0, "Lose low occupancy", default = "on an axis")]
# one table: per region, order and metric
inc <- zt[metric == "incidence"]; inc[, `:=`(dD = (D1 - D0), dD_year = (D1 - D0) / dt, H_year = H / dt, F_year = F / dt, net_year = net / dt)]
a <- merge(inc, un, by = c("regional_level", "q"), suffixes = c("", "_u")); a <- merge(a, reg[, .(regional_level, dataset_id, checklist, matched, concept, pattern, r_beta, r_alpha, r_alpha_site, r_gamma, alpha0, alpha1, gamma_start, gamma_end)], by = "regional_level")
cls <- function(est, se, z = 1.645) fifelse(is.na(se), NA_character_, fifelse(est - z * se > 0, "differentiation", fifelse(est + z * se < 0, "homogenisation", "no clear change")))
a[, `:=`(cls_W = cls(est_r_beta, se_r_beta), cls_Z = cls(est_dD, se_dD), cls_Zt = cls(est_dD_tilde, se_dD_tilde), sign_W = sign(est_r_beta), sign_Z = sign(dD_year))]
fwrite(a, paste0(out, "region_comparison.csv"))
# directional agreement, rank correlation and class frequencies by order
P <- a[matched == TRUE]
agree <- P[, .(regions = .N, spearman_beta_vs_dD = cor(est_r_beta, dD_year, method = "spearman"), spearman_beta_vs_dDtilde = cor(est_r_beta, est_dD_tilde, method = "spearman"),
  agree_direction_all = mean(sign_W == sign_Z), both_clear = sum(cls_W %in% c("homogenisation", "differentiation") & cls_Z %in% c("homogenisation", "differentiation")),
  agree_direction_both_clear = mean((cls_W == cls_Z)[which(cls_W %in% c("homogenisation", "differentiation") & cls_Z %in% c("homogenisation", "differentiation"))]),
  W_homog = mean(cls_W == "homogenisation", na.rm = TRUE), W_diff = mean(cls_W == "differentiation", na.rm = TRUE), W_none = mean(cls_W == "no clear change", na.rm = TRUE),
  Z_homog = mean(cls_Z == "homogenisation", na.rm = TRUE), Z_diff = mean(cls_Z == "differentiation", na.rm = TRUE), Z_none = mean(cls_Z == "no clear change", na.rm = TRUE),
  point_W_homog = mean(est_r_beta < 0), point_Z_homog = mean(dD_year < 0)), by = q]
fwrite(agree, paste0(out, "agreement_by_order.csv")); options(width = 200, digits = 3); print(agree)
fwrite(P[!is.na(cls_W) & !is.na(cls_Z), .N, .(q, whittaker = cls_W, zeta = cls_Z)], paste0(out, "classification_contingency.csv"))
# near-zero sensitivity (point estimates)
thr <- rbindlist(lapply(c(.001, .0025, .005), function(t) P[, .(tau_beta = t, tau_D = t / 2, W_near_zero = mean(abs(est_r_beta) < t), W_homog = mean(est_r_beta < -t), W_diff = mean(est_r_beta > t),
  Z_near_zero = mean(abs(dD_year) < t / 2), Z_homog = mean(dD_year < -t / 2), Z_diff = mean(dD_year > t / 2)), by = q])); fwrite(thr, paste0(out, "near_zero_sensitivity.csv"))
# synthesis with study-level cluster bootstrap
boot <- function(d, f, B = 2000) { ids <- unique(d$dataset_id); sp <- split(d, d$dataset_id); v <- replicate(B, f(rbindlist(sp[sample(ids, length(ids), TRUE)]))); c(est = f(d), lo = quantile(v, .025, na.rm = TRUE), hi = quantile(v, .975, na.rm = TRUE)) }
sets <- list(all_matched = a[matched == TRUE], all_rebuilt = copy(a), resurvey = a[matched == TRUE & checklist == FALSE], checklist = a[matched == TRUE & checklist == TRUE])
syn <- rbindlist(lapply(names(sets), function(s) rbindlist(lapply(c(2, 3, 4, 6), function(qq) { d <- sets[[s]][q == qq]; if (nrow(d) < 5) return(NULL)
  rows <- list(mean_r_beta = function(x) mean(x$est_r_beta), mean_dD_year = function(x) mean(x$dD_year), share_W_homog = function(x) mean(x$est_r_beta < 0), share_Z_homog = function(x) mean(x$dD_year < 0), mean_H_year = function(x) mean(x$H_year), mean_F_year = function(x) mean(x$F_year))
  rbindlist(lapply(names(rows), function(n) { b <- boot(d, rows[[n]], 1000); data.table(set = s, q = qq, regions = nrow(d), studies = uniqueN(d$dataset_id), quantity = n, est = b[1], lo = b[2], hi = b[3]) })) }))))
fwrite(syn, paste0(out, "synthesis.csv")); print(syn[set == "all_matched" & q %in% c(2, 6)])
# Tatsumi parts by mandala category (matched regions), and by Whittaker class
parts <- function(d, by) d[, .(regions = .N, loss_hom = mean(loss_hom), gain_hom = mean(gain_hom), loss_dif = mean(loss_dif), gain_dif = mean(gain_dif), H = mean(H), F = mean(F), net = mean(net), abs_net = mean(abs(net)), share_gain_in_H = mean(gain_hom) / (mean(loss_hom) + mean(gain_hom)), share_loss_in_F = mean(loss_dif) / (mean(loss_dif) + mean(gain_dif))), by = by]
fwrite(parts(P, c("q", "concept")), paste0(out, "tatsumi_by_mandala_category.csv")); fwrite(parts(P, c("q", "cls_W")), paste0(out, "tatsumi_by_whittaker_class.csv"))
st <- P[, .(regions = .N, stable_regions = sum(cls_W == "no clear change", na.rm = TRUE), median_H_stable = median(H[which(cls_W == "no clear change")]), median_F_stable = median(F[which(cls_W == "no clear change")]), median_abs_net_stable = median(abs(net[which(cls_W == "no clear change")])),
  share_stable_with_H_and_F_above_0.05 = mean(H[which(cls_W == "no clear change")] > .05 & F[which(cls_W == "no clear change")] > .05)), by = q]; fwrite(st, paste0(out, "stable_regions_hidden_change.csv")); print(st)
# disagreements
Wc <- c("homogenisation", "differentiation")
dg <- rbind(
  P[q == 2 & cls_W == "homogenisation" & cls_Z == "differentiation", .(type = "Whittaker homogenisation, pairwise zeta differentiation", regional_level, q)],
  P[q == 2 & cls_W == "differentiation" & cls_Z == "homogenisation", .(type = "Whittaker differentiation, pairwise zeta homogenisation", regional_level, q)])
hi <- dcast(a[matched == TRUE & q %in% c(2, 6)], regional_level ~ q, value.var = c("est_dD", "se_dD")); hi[, c2 := cls(`est_dD_2`, `se_dD_2`)]; hi[, c6 := cls(`est_dD_6`, `se_dD_6`)]
dg <- rbind(dg, hi[c2 == "homogenisation" & c6 == "differentiation", .(type = "pairwise zeta homogenisation, order-6 differentiation", regional_level, q = 6L)], hi[c2 == "differentiation" & c6 == "homogenisation", .(type = "pairwise zeta differentiation, order-6 homogenisation", regional_level, q = 6L)],
  P[q == 2 & cls_W == "no clear change" & abs(dD_year) > .002, .(type = "Whittaker stable, pairwise zeta changes clearly", regional_level, q)])
fwrite(dg, paste0(out, "disagreement_regions.csv")); print(dg[, .N, type])
# attribute disagreements: estimation (an interval contains zero), support (few sites), or both intervals clear (ecological difference)
dd <- merge(dg, a[, .(regional_level, q, n_sites, est_r_beta, se_r_beta, est_dD, se_dD, cls_W, cls_Z, gamma_start, gamma_end, alpha0, alpha1)], by = c("regional_level", "q")); dd[, `:=`(both_clear = cls_W %in% Wc & cls_Z %in% Wc, few_sites = n_sites < 10)]
fwrite(dd, paste0(out, "disagreement_attribution.csv")); print(dd[, .(regions = .N, share_both_clear = mean(both_clear), share_few_sites = mean(few_sites), median_sites = median(n_sites)), type])
