source("docs/experimental/spatiotemporal/phase6_joint_model/scripts/common.R")
library(data.table)
rd <- function(n) as.data.table(read_result(n)); q <- function(x, p) unname(quantile(x, p, na.rm = TRUE))
# Joint model against true expected dissimilarity.
J <- rd("recovery_joint_truth")
J[, skill := 1 - rmse_truth^2 / sd_truth^2]
js <- J[, .(panels = .N, cor = mean(cor, na.rm = TRUE), cor_lower = q(cor, .05), slope = median(slope, na.rm = TRUE), slope_lower = q(slope, .05), slope_upper = q(slope, .95),
  bias = mean(bias), rmse_truth = mean(rmse_truth), sd_truth = mean(sd_truth), noise = mean(noise), undefined_cor = mean(!is.finite(cor))), by = .(scenario, niche, scheme, class, model)]
# The slope is undefined where the truth does not vary (null cells).
js[sd_truth < 1e-6, c("cor", "slope", "slope_lower", "slope_upper") := NA_real_]
js[, captured := slope >= .8 & slope <= 1.25]
write_result(js[, .(cells = sum(is.finite(slope)), captured = sum(captured, na.rm = TRUE)), by = .(scenario, niche, model)], "recovery_joint_capture")
write_result(js, "recovery_joint_summary")
w <- dcast(J[scenario == "joint"], niche + scheme + class + replicate ~ model, value.var = "rmse_truth")
v <- w[, .(original = mean(original), extended = mean(extended), deviations = mean(extended_deviations), extended_better = mean(extended < original),
           deviations_better = mean(extended_deviations < extended)), by = .(niche, scheme, class)]
v[, `:=`(extended_confirmed = extended < original, deviations_confirmed = deviations < extended)]
write_result(v, "recovery_joint_verdict_cells")
write_result(v[, .(cells = .N, extended_cells = sum(extended_confirmed), deviation_cells = sum(deviations_confirmed), extended = all(extended_confirmed), deviations = all(deviations_confirmed)), by = niche], "recovery_joint_verdict")
K <- rd("recovery_joint_known")
write_result(K[, .(panels = .N, truth = truth[1], truth_mean = mean(truth), estimate = mean(estimate), bias = mean(estimate - truth), sd = sd(estimate), rmse = sqrt(mean((estimate - truth)^2)),
  lower = q(estimate - truth, .05), upper = q(estimate - truth, .95)), by = .(lambda, term)], "recovery_known_summary")
I <- rd("recovery_joint_importance")[task == "strict" & loss == "mse"]
r <- I[is.finite(importance), .(feature = feature[which.max(importance)], top = max(importance)), by = .(scenario, niche, model, method, class, replicate)]
rk <- r[, .N, by = .(scenario, niche, model, method, class, feature)][, share := N / sum(N), by = .(scenario, niche, model, method, class)]
write_result(rk, "recovery_joint_rank")
write_result(I[is.finite(importance), .(mean = mean(importance), lower = q(importance, .05), upper = q(importance, .95), positive = mean(importance > 0)), by = .(scenario, niche, model, method, class, feature)], "recovery_joint_importance_summary")
# Local composition.
L <- rd("recovery_local_truth"); L[, skill := 1 - rmse^2 / sd_truth^2]
ls <- L[, .(panels = .N, cor = mean(cor, na.rm = TRUE), cor_lower = q(cor, .05), slope = median(slope, na.rm = TRUE), slope_lower = q(slope, .05), slope_upper = q(slope, .95), bias = mean(bias),
  rmse = mean(rmse), sd_truth = mean(sd_truth), mean_truth = mean(mean_truth), negative = mean(negative), undefined_cor = mean(!is.finite(cor))), by = .(scenario, effect, method, process, model)]
ls[, captured := slope >= .8 & slope <= 1.25]
write_result(ls, "recovery_local_summary")
lw <- dcast(L, scenario + effect + method + process + replicate ~ model, value.var = "rmse")
lv <- lw[, .(linear = mean(linear), simplex = mean(simplex), simplex_better = mean(simplex < linear)), by = .(scenario, effect, method, process)]
lv[, confirmed := simplex < linear]
write_result(lv, "recovery_local_verdict")
Z <- rd("recovery_local_importance")[feature_type == "predictor"]
Z[, process := sub("^(ce|se|ex)_", "", response)]
Z[, metric := fifelse(grepl("^ex_", response), "excess", fifelse(grepl("^se_", response), "squared", fifelse(grepl("^ce_", response), "ce", "squared")))]
Z <- Z[process %in% c("expansion", "contraction", "redistribution") & metric != "ce"]
zr <- Z[is.finite(importance), .(feature = feature[which.max(importance)], top = max(importance)), by = .(scenario, effect, method, model, metric, process, replicate)]
write_result(zr[, .N, by = .(scenario, effect, method, model, metric, process, feature)][, share := N / sum(N), by = .(scenario, effect, method, model, metric, process)], "recovery_local_rank")
write_result(Z[is.finite(importance), .(mean = mean(importance), lower = q(importance, .05), upper = q(importance, .95), positive = mean(importance > 0), improvement = mean(total_improvement)),
  by = .(scenario, effect, method, model, metric, process, feature)], "recovery_local_importance_summary")
# Lakes, paired original versus extended.
A <- rd("lake_joint_scores")[!(geography)]; B <- rd("lake_extended_scores")
k <- c("dataset", "metric", "q", "seed", "method", "task", "fold", "class")
a <- A[model == "M1", c(k, "ce", "mse"), with = FALSE]; b <- B[model %in% c("M1", "M3"), c(k, "model", "ce", "mse"), with = FALSE]
b <- dcast(b, dataset + metric + q + seed + method + task + fold + class ~ model, value.var = c("ce", "mse"))
m <- merge(a, b, by = k)
lk <- m[, .(folds = .N, ce_gain = mean(ce - ce_M1), extended_better = mean(ce_M1 < ce), rmse_original = sqrt(mean(mse)), rmse_extended = sqrt(mean(mse_M1)), rmse_deviations = sqrt(mean(mse_M3))), by = .(dataset, metric, q, method, task, class)]
write_result(lk, "lake_extended_comparison")
write_result(lk[class == "overall", .(schemes = .N, better_schemes = sum(ce_gain > 0), preferred = all(ce_gain > 0)), by = .(dataset, metric, q)], "lake_extended_verdict")
lx <- rd("lake_extended_importance")[fold == "pooled"]
write_result(lx[, .(importance = mean(importance), min_seed = min(importance), max_seed = max(importance), improvement = mean(total_improvement), seeds = .N), by = .(dataset, metric, q, method, task, class, loss, feature)], "lake_extended_importance_summary")
