# Confirmation and lake summaries. Run from this folder.
library(data.table); options(width=200)
C <- fread("results/recovery_capture.csv"); I <- fread("results/recovery_importance.csv"); H <- fread("results/hard_importance.csv")
target <- function(r) ifelse(grepl("gain", r), "E1", "E2")
top <- I[, .(first = feature[which.max(importance)], skill = skill[1], n = .N), .(type, family, response, method, effect, rep)]
A <- top[, .(panels = .N, true_first = 100*mean(first == target(response)), max_any = 100*max(table(first))/.N, skill = median(skill)), .(type, family, response, method, effect)]
B <- C[, .(cor = median(cor, na.rm=TRUE), slope = median(slope, na.rm=TRUE), slope_lo = quantile(slope,.1,na.rm=TRUE), slope_hi = quantile(slope,.9,na.rm=TRUE)), .(type, family, response, method, effect)]
R <- merge(A, B, by = c("type","family","response","method","effect"), all = TRUE); num <- c("true_first","max_any","skill","cor","slope","slope_lo","slope_hi")
R[, (num) := lapply(.SD, round, 3), .SDcols = num]; fwrite(R, "results/confirmation_recovery.csv"); print(R, nrows = 300)
h <- H[, .(first = feature[which.max(importance)], skill = skill[1]), .(kind, type, response, effect, rep)]
h <- h[, .(panels = .N, D1 = 100*mean(first %in% c("E1","T")), D2 = 100*mean(first %in% c("E2","R")), noise = 100*mean(grepl("noise", first)), skill = round(median(skill),3)), .(kind, type, response, effect)]
fwrite(h, "results/confirmation_hard.csv"); print(h, nrows = 200)
J <- fread("results/lake_joint.csv"); J[, dev := ce - entropy]
u <- J[model == "M1" & class == "overall", .(dev = weighted.mean(dev, n)), .(dataset, metric, method, seed, design)]
# Deviance is in the family of each metric; the comparison is within a row only.
w <- dcast(u, dataset + metric + method + seed ~ design, value.var = "dev")
w <- w[, .(original = signif(mean(original), 4), extended = signif(mean(extended), 4), change_pct = round(100 * mean(extended / original - 1), 1), seeds_better = sum(extended < original)), .(dataset, metric, method)]
fwrite(w, "results/lake_joint_summary.csv"); print(w)
v <- dcast(J[class == "overall", .(dev = weighted.mean(dev, n)), .(dataset, metric, method, seed, design, model)], dataset + metric + method + seed + design ~ model, value.var = "dev")
print(v[design == "original", .(skill_vs_nuisance = mean(1 - M1 / nuisance), skill_vs_intercept = mean(1 - M1 / intercept)), .(dataset, metric, method)])
