# Compact numerical summaries used by the report: held-out RMSE and skill, predictor-rank stability, endpoint incompatibility.
suppressMessages(library(data.table)); R <- "docs/experimental/spatiotemporal/phase11_empirical_benchmarks/results/"
js <- fread(paste0(R, "A_joint_scores.csv"))[weighting == "balanced" & adjust == TRUE & class %in% c("spatial", "temporal", "mixed")]
rm <- js[, .(rmse = sqrt(mean(mse))), .(q, method, class, mask)]; rm <- dcast(rm, q + method + class ~ mask, value.var = "rmse"); setnames(rm, c("0", "3"), c("rmse_nuisance", "rmse_full"))
rm[, `:=`(skill = 1 - (rmse_full / rmse_nuisance)^2, system = "A fish, joint dissimilarity")]; fwrite(rm, paste0(R, "A_heldout_rmse.csv"))
sc <- fread(paste0(R, "A_scores.csv"))[task == "dynamic" & adjust == TRUE & metric == "incidence" & validation == "temporal" & component %in% c("loss_hom", "loss_dif", "gain_hom", "gain_dif", "total")]
sc <- sc[mask %in% c(0, max(mask)) & model %in% c("independent", "reconciled")]; sc[, mask := ifelse(mask == 0, "nuisance", "full")]
ep <- sc[, .(loss = mean(loss), maximum_violation = max(maximum_violation, na.rm = TRUE), share_violating = mean(violation, na.rm = TRUE)), .(q, model, component, mask)]; fwrite(ep, paste0(R, "A_reconciliation.csv"))
bs <- fread(paste0(R, "B_regression_scores.csv"))[adjust == TRUE & scheme == "theme" & component %in% c("loss_hom", "loss_dif", "gain_hom", "gain_dif", "total") & model %in% c("independent", "reconciled")]
bs <- bs[mask %in% c(0, max(mask))]; bs[, mask := ifelse(mask == 0, "nuisance", "full")]
be <- bs[, .(loss = mean(loss), maximum_violation = max(maximum_violation, na.rm = TRUE), share_violating = mean(violation, na.rm = TRUE)), .(q, model, component, mask)]; fwrite(be, paste0(R, "B_reconciliation.csv"))
# rank stability of the importance ordering across folds is not stored per fold by the Phase VIII code; stability is reported across orders and validation schemes.
ia <- fread(paste0(R, "A_importance.csv"))[task == "dynamic" & adjust == TRUE & model == "independent" & metric == "incidence" & component %in% c("loss_hom", "loss_dif", "gain_hom", "gain_dif")]
st <- ia[, .(top = feature[which.max(importance)]), .(q, validation, component)][, .(share_depth_first = mean(top == "log_depth"), n = .N), component]; fwrite(st, paste0(R, "A_rank_stability.csv"))
print(rm[order(method, class, q)]); print(ep[model == "reconciled" | component == "total"][order(q, model, component, mask)][1:24]); print(be[order(q, model, component, mask)][1:16]); print(st)
