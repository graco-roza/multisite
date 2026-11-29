# Compact summaries of the raw fits (raw/ is not committed).
source("docs/experimental/spatiotemporal/phase9_bird_monitoring/scripts/common.R"); library(data.table)
tag <- Sys.getenv("ST9_TAG", ""); w9 <- write9; write9 <- function(x, name, raw = FALSE) w9(x, paste0(name, tag), raw)
S <- fread(file.path(root9, paste0("raw/fit_scores", tag, ".csv"))); I <- fread(file.path(root9, paste0("raw/fit_importance", tag, ".csv")))
S[task == "joint", `:=`(loss = mse, component = class, model = "joint")]; S <- S[weighting %in% c(NA, "balanced")]; S[, full := mask == max(mask), .(id)]
key <- c("task", "q", "metric", "lag", "validation", "scheme", "seed", "adjust", "model", "component", "reorganisation")
S[, lag := fifelse(is.na(lag), -1, as.numeric(lag))]; I[, lag := fifelse(is.na(lag), -1, as.numeric(lag))]
perf <- S[is.finite(loss), .(loss0 = mean(loss[mask == 0]), lossF = mean(loss[full]), extrapolation = mean(extrapolation, na.rm = TRUE), violation = mean(violation[full], na.rm = TRUE), n = mean(n[full])), by = key]
perf[, `:=`(skill = 1 - lossF / loss0, rmse0 = sqrt(loss0), rmseF = sqrt(lossF))]; perf[lag == -1, lag := NA]
write9(perf, "performance")
I <- I[model %in% c("independent", "reconciled", "simplex", "joint") & (is.na(weighting) | weighting == "balanced")]; I[task == "joint", component := class]; I[task == "joint", model := "joint"]
imp <- I[, .(importance = mean(importance), sd = sd(importance), seeds = .N, skill = mean(skill)), by = c(key[-c(7)], "feature")]; imp[lag == -1, lag := NA]
imp[, rank := frank(-importance, ties.method = "min"), by = eval(key[-7])]; write9(imp, "importance")
# Stability of the predictor ranking across sampling seeds, validation schemes and geographic adjustment.
sp <- function(a, b) if (length(a) > 2 && sd(a) > 0 && sd(b) > 0) cor(a, b, method = "spearman") else NA_real_
Ip <- I[scheme == "predictor"]; gk <- c("task", "q", "metric", "lag", "model", "component", "reorganisation")
seedr <- Ip[validation %in% c("temporal", "held_site") & seed %in% 1:3, { w <- dcast(.SD, feature ~ seed, value.var = "importance"); if (ncol(w) >= 4) .(rho_12 = sp(w[["1"]], w[["2"]]), rho_13 = sp(w[["1"]], w[["3"]]), rho_23 = sp(w[["2"]], w[["3"]])) else NULL }, by = c(gk, "validation", "adjust")]
seedr[, rho_seed := rowMeans(cbind(rho_12, rho_13, rho_23), na.rm = TRUE)]
vr <- Ip[seed == 1 & adjust & validation %in% c("temporal", "held_site", "geographic"), { w <- dcast(.SD, feature ~ validation, value.var = "importance"); .(rho_temporal_heldsite = if (all(c("temporal", "held_site") %in% names(w))) sp(w$temporal, w$held_site) else NA_real_,
   rho_temporal_geographic = if ("geographic" %in% names(w)) sp(w$temporal, w$geographic) else NA_real_) }, by = gk]
ar <- Ip[seed == 1 & validation %in% c("temporal", "held_site"), { w <- dcast(.SD, feature ~ adjust, value.var = "importance"); .(rho_adjusted_unadjusted = sp(w[["TRUE"]], w[["FALSE"]]), top_adjusted = w$feature[which.max(w[["TRUE"]])], top_unadjusted = w$feature[which.max(w[["FALSE"]])]) }, by = c(gk, "validation")]
write9(seedr[, lapply(.SD, mean, na.rm = TRUE), .SDcols = c("rho_seed"), by = c(gk, "validation", "adjust")], "rank_stability_seeds"); write9(vr, "rank_stability_validation"); write9(ar, "rank_stability_geography")
# Trends. Network-wide spatial dissimilarity (all observed routes each year) versus matched annual change.
st <- fread(file.path(root9, "results/trajectory_static.csv")); dy <- fread(file.path(root9, "results/trajectory_dynamic.csv"))
tr <- st[component %in% c("turnover", "nestedness", "occupancy", "numerical"), { m <- lm(mean ~ initial, .SD); ci <- confint(m)["initial", ]; .(slope = coef(m)["initial"], lo = ci[1], hi = ci[2], first = mean[initial == min(initial)], last = mean[initial == max(initial)], zero_sharing = mean(zero_sharing), saturation = mean(saturation)) }, by = .(q, metric, seed, component)]
d_net <- st[, .(D = mean(dissimilarity), sat = mean(saturation), zs = mean(zero_sharing)), by = .(q, metric, seed, initial)]
tn <- d_net[, { m <- lm(D ~ initial); ci <- confint(m)["initial", ]; .(slope = coef(m)["initial"], lo = ci[1], hi = ci[2], first = D[initial == min(initial)], last = D[initial == max(initial)], saturation = mean(sat), zero_sharing = mean(zs)) }, by = .(q, metric, seed)]
write9(tr[, .(slope = mean(slope), lo = mean(lo), hi = mean(hi), first = mean(first), last = mean(last)), .(q, metric, component)], "trend_static_components"); write9(tn[, lapply(.SD, mean), .(q, metric), .SDcols = c("slope", "lo", "hi", "first", "last", "saturation", "zero_sharing")], "trend_network")
a1 <- dy[lag == 1 & component %in% c("loss_hom", "loss_dif", "gain_hom", "gain_dif")]; w <- dcast(a1, q + metric + seed + initial + final + rows + delta + D0 + D1 + zero_sharing + raw_zeta + richness ~ component, value.var = "mean")
write9(w[, .(delta = mean(delta), loss_hom = mean(loss_hom), loss_dif = mean(loss_dif), gain_hom = mean(gain_hom), gain_dif = mean(gain_dif), rows = mean(rows), zero_sharing = mean(zero_sharing)), .(q, metric, initial)], "matched_annual")
mt <- w[, .(mean_delta = mean(delta), se = sd(delta) / sqrt(.N), sum_delta = sum(delta), periods = .N, loss_hom = mean(loss_hom), loss_dif = mean(loss_dif), gain_hom = mean(gain_hom), gain_dif = mean(gain_dif), zero_sharing = mean(zero_sharing)), .(q, metric, seed)][, lapply(.SD, mean), .(q, metric), .SDcols = !"seed"]
write9(merge(mt, tn[, .(network_change = mean(last - first)), .(q, metric)], by = c("q", "metric")), "matched_vs_network")
w5 <- dy[lag %in% c(5, 10) & component %in% c("loss_hom", "loss_dif", "gain_hom", "gain_dif")]; write9(w5[, .(rows = mean(rows), delta = mean(delta), mean = mean(mean)), .(q, metric, lag, component)], "matched_long_lags")
write9(perf[task == "dynamic" & model %in% c("independent", "reconciled") & component == "total" & scheme == "predictor" & adjust, .(rmse = mean(rmseF), rmse0 = mean(rmse0), violation = mean(violation)), .(q, metric, lag, validation, model)], "reconciliation")
cat("done\n")
# Sensitivity of the network trend to the first years, when the network was small and changed fastest (audit_years.csv).
yrs <- function(from) d_net[initial >= from, { m <- lm(D ~ initial); ci <- confint(m)["initial", ]; .(slope = coef(m)["initial"], lo = ci[1], hi = ci[2]) }, by = .(q, metric, seed)][, lapply(.SD, mean), .(q, metric), .SDcols = c("slope", "lo", "hi")]
write9(rbind(cbind(from = 2007, yrs(2007)), cbind(from = 2011, yrs(2011)), cbind(from = 2014, yrs(2014))), "trend_network_windows"); print(rbind(cbind(from = 2011, yrs(2011))))
