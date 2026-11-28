source("docs/experimental/spatiotemporal/phase6_joint_model/scripts/common.R")
DT <- data.table::as.data.table
rd <- function(n) DT(read_result(n))
# Mean over folds within a replicate first, so replicates are the units.
rep_scores <- function(S, by) S[, .(ce = mean(ce), excess = mean(ce - entropy), mse = mean(mse), bias = mean(bias)), by = c(by, "method", "task", "model", "class")]
gain <- function(R, by) {
  w <- data.table::dcast(R, as.formula(paste(paste(c(by, "method", "task", "class"), collapse = "+"), "~ model")), value.var = c("ce", "mse"))
  models <- sub("^ce_", "", grep("^ce_", names(w), value = TRUE))
  bind_rows(lapply(setdiff(models, "M1"), function(m) data.frame(w[, c(by, "method", "task", "class"), with = FALSE], against = m,
    d_ce = w[[paste0("ce_", m)]] - w$ce_M1, r_mse = 1 - w$mse_M1 / w[[paste0("mse_", m)]])))
}
q <- function(x, p) unname(quantile(x, p, na.rm = TRUE))
summarize_gain <- function(G, by) DT(G)[is.finite(d_ce), .(replicates = .N, mean_ce_gain = mean(d_ce), ce_lower = q(d_ce, .05), ce_upper = q(d_ce, .95),
  M1_better = mean(d_ce > 0), median_mse_gain = median(r_mse)), by = c(by, "method", "task", "class", "against")]
rank_of <- function(I, by) I[class != "x", .(feature = feature[which.max(importance)], top = max(importance)), by = c(by, "method", "task", "class", "loss")]
imp_sum <- function(I, by) I[is.finite(importance), .(mean = mean(importance), lower = q(importance, .05), upper = q(importance, .95), positive = mean(importance > 0)),
  by = c(by, "method", "task", "class", "loss", "feature")]
write_rank <- function(I, by, name) {
  r <- rank_of(I, c(by, "replicate"))
  write_result(r[, .(replicates = .N, freq = .N / 1), by = c(by, "method", "task", "class", "loss", "feature")][, share := freq / sum(freq), by = c(by, "method", "task", "class", "loss")][, !"freq"], name)
}
do <- function(prefix, by) {
  S <- rd(paste0(prefix, "_scores")); I <- rd(paste0(prefix, "_importance"))
  R <- rep_scores(S, c(by, "replicate")); G <- gain(R, c(by, "replicate"))
  write_result(R[, .(replicates = .N, ce = mean(ce), excess = mean(excess), rmse = sqrt(mean(mse)), bias = mean(bias)), by = c(by, "method", "task", "model", "class")], paste0(prefix, "_summary_scores"))
  write_result(summarize_gain(G, by), paste0(prefix, "_summary_gain"))
  write_result(imp_sum(I, by), paste0(prefix, "_summary_importance"))
  write_rank(I, by, paste0(prefix, "_summary_rank"))
  # Predeclared M3 trigger and retention.
  trig <- DT(G)[against %in% c("M0", "nuisance") & !class %in% c("overall", "overall_natural") & is.finite(d_ce), .(M1_worse = mean(d_ce < 0)), by = c(by, "method", "task", "class", "against")]
  trig[, triggered := M1_worse > .5]
  write_result(trig, paste0(prefix, "_m3_trigger"))
  if ("M3" %in% G$against) {
    ret <- DT(G)[against == "M3" & is.finite(d_ce), .(M3_better = mean(d_ce < 0), mean_M3_gain = -mean(d_ce)), by = c(by, "method", "task", "class")]
    write_result(ret, paste0(prefix, "_m3_comparison"))
    write_result(ret[, .(min_overall_share = min(M3_better[class == "overall"]), min_class_gain = min(mean_M3_gain[class %in% st6_classes]),
      retained = all(M3_better[class == "overall"] >= .8) && all(mean_M3_gain[class %in% st6_classes] > 0)), by = by], paste0(prefix, "_m3_retention"))
  }
}
do("sim_joint", "scenario")
do("sim_irregular", c("scheme", "rate"))
do("sim_orders", c("scenario", "q"))

# Process simulations.
I <- rd("sim_process_importance"); K <- c("scenario", "effect", "budget", "design", "mode")
P <- I[feature_type == "predictor"]
proc <- c("expansion", "contraction", "redistribution", "numerical", "joint", "total_change", "total")
P <- P[response %in% proc]
write_result(P[is.finite(importance), .(mean = mean(importance), lower = q(importance, .05), upper = q(importance, .95), positive = mean(importance > 0),
  improvement = mean(total_improvement), improved = mean(total_improvement > 0)), by = c(K, "response", "feature")], "sim_process_summary_importance")
r <- P[is.finite(importance), .(feature = feature[which.max(importance)], top = max(importance)), by = c(K, "response", "replicate")]
write_result(r[, .(N = .N), by = c(K, "response", "feature")][, share := N / sum(N), by = c(K, "response")][], "sim_process_summary_rank")
g <- I[feature_type == "group" & response %in% proc & is.finite(importance)]
write_result(g[, .(mean = mean(importance), lower = q(importance, .05), upper = q(importance, .95), positive = mean(importance > 0)), by = c(K, "response", "feature")], "sim_process_summary_groups")
tcomp <- function(S, by) {
  S <- S[model %in% c("full", "nuisance")]
  val <- intersect(c("expansion", "contraction", "redistribution", "numerical", "joint", "total_change"), names(S))
  L <- data.table::melt(S, id.vars = c(by, "replicate", "design", "method", "mode", "fold", "model"), measure.vars = val, variable.name = "response")
  # Structurally inactive processes have numerically zero loss and no skill to compare.
  L <- L[is.finite(value), .(value = mean(value)), by = c(by, "replicate", "design", "method", "mode", "model", "response")]
  w <- data.table::dcast(L, as.formula(paste(paste(c(by, "replicate", "method", "mode", "response"), collapse = "+"), "~ model + design")), value.var = "value")
  w <- w[nuisance_with_T > 1e-12]
  w[, .(replicates = .N, skill_without_T = mean(1 - full_without_T / nuisance_without_T), skill_with_T = mean(1 - full_with_T / nuisance_with_T),
        skill_with_lower = q(1 - full_with_T / nuisance_with_T, .05), skill_with_upper = q(1 - full_with_T / nuisance_with_T, .95),
        beats_nuisance_without = mean(full_without_T < nuisance_without_T), beats_nuisance_with = mean(full_with_T < nuisance_with_T),
        T_improves = mean(full_with_T < full_without_T), mean_relative_T_gain = mean(1 - full_with_T / full_without_T)), by = c(by, "method", "mode", "response")]
}
write_result(tcomp(rd("sim_process_scores"), c("scenario", "effect", "budget")), "sim_process_summary_skill")
write_result(tcomp(rd("sim_process_swap_scores"), c("set", "effect")), "sim_process_summary_swap")
sg <- rd("sim_process_signal")
write_result(sg[, .(rms_signal = mean(rms_signal), sd_process = mean(sd_process), signal_variance_share = mean(rms_signal^2 / sd_process^2), nonzero = mean(mean_events)),
  by = .(scenario, effect, budget, driver, process)], "sim_process_summary_signal")

# Lakes.
S <- rd("lake_joint_scores"); S[, config := paste(dataset, metric, q, geography)]
F <- S[, .(ce = mean(ce), mse = mean(mse)), by = .(dataset, metric, q, geography, seed, method, task, fold, model, class)]
R <- rep_scores(S, c("dataset", "metric", "q", "geography"))
write_result(R, "lake_joint_summary_scores")
F[, replicate := paste(seed, fold)]
G <- gain(F[, .(dataset, metric, q, geography, replicate, method, task, model, class, ce, mse)], c("dataset", "metric", "q", "geography", "replicate"))
write_result(summarize_gain(G, c("dataset", "metric", "q", "geography")), "lake_joint_summary_gain")
ret <- DT(G)[against == "M3" & is.finite(d_ce), .(M3_better = mean(d_ce < 0), gain = -mean(d_ce)), by = .(dataset, metric, q, method, task, class)]
write_result(ret, "lake_m3_comparison")
write_result(ret[, .(min_overall_share = min(M3_better[class == "overall"]), min_class_gain = min(gain[class %in% st6_classes]),
  retained = all(M3_better[class == "overall"] >= .8) && all(gain[class %in% st6_classes] > 0)), by = .(dataset, metric, q)], "lake_m3_retention")
L <- rd("lake_joint_importance")
write_result(L[fold == "pooled", .(importance = mean(importance), min_seed = min(importance), max_seed = max(importance), improvement = mean(total_improvement), seeds = .N),
  by = .(dataset, metric, q, geography, method, task, class, loss, feature)], "lake_joint_summary_importance")
fr <- L[fold != "pooled" & loss == "ce" & q == 2, .(importance = mean(importance)), by = .(dataset, metric, geography, method, task, class, feature, fold)]
write_result(fr[, .(min_fold = min(importance), max_fold = max(importance), positive_folds = sum(importance > 0), folds = .N), by = .(dataset, metric, geography, method, task, class, feature)], "lake_joint_fold_range")
V <- rd("lake_process_scores")
val <- intersect(c("expansion", "contraction", "redistribution", "numerical", "joint", "total_change"), names(V))
M <- data.table::melt(V[model %in% c("full", "nuisance")], id.vars = c("dataset", "response", "design", "method", "fold", "model"), measure.vars = val, variable.name = "outcome")
M <- M[is.finite(value), .(value = mean(value)), by = .(dataset, response, design, method, model, outcome)]
w <- data.table::dcast(M, dataset + response + method + outcome ~ model + design, value.var = "value")[nuisance_with_T > 1e-12]
w[, `:=`(skill_without_T = 1 - full_without_T / nuisance_without_T, skill_with_T = 1 - full_with_T / nuisance_with_T, T_gain = 1 - full_with_T / full_without_T)]
write_result(w, "lake_process_summary_skill")
write_result(w[outcome == "joint", .(all_improve = all(T_gain > 0), min_gain = min(T_gain), max_gain = max(T_gain)), by = .(dataset, response)], "lake_T_retention")
# Validity diagnostics over all fitted predictions.
E <- bind_rows(lapply(c("sim_joint", "sim_irregular", "sim_orders", "lake_joint"), function(n) { x <- rd(paste0(n, "_scores"));
  data.frame(source = n, fits = nrow(x), min_prediction = min(x$min_pred), max_prediction = max(x$max_pred), no_inner_folds = mean(x$inner == 0), rank_deficient = mean(x$rank < x$columns)) }))
write_result(E, "validity")
