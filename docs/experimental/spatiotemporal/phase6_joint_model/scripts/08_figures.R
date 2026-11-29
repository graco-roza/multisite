source("docs/experimental/spatiotemporal/phase6_joint_model/scripts/common.R")
if (!l10n_info()[["UTF-8"]]) stop("Run figure scripts in a UTF-8 locale, for example LC_ALL=en_US.UTF-8.")
library(ggplot2); library(patchwork)
cls <- c(spatial = "#0d6fb8", temporal = "#c2541b", mixed = "#7a4fb0", overall = "#8a8a00")
prc <- c(expansion = "#0d6fb8", contraction = "#c2541b", redistribution = "#7a4fb0", numerical = "#8a8a00")
ink <- "#2b2b2a"
theme_set(theme_minimal(base_size = 10.5) + theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e8e7e4", linewidth = .3),
  legend.position = "bottom", plot.title.position = "plot", plot.caption.position = "plot", text = element_text(colour = ink),
  plot.caption = element_text(colour = "#5c5b58", hjust = 0, size = 8.3), strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold", size = 12)))
save <- function(p, name, width = 9, height = 5) {
  ggsave(file.path(phase, "figures", paste0(name, ".pdf")), p, width = width, height = height, device = cairo_pdf)
  ggsave(file.path(phase, "figures", paste0(name, ".png")), p, width = width, height = height, dpi = 220, bg = "white")
}
fc <- function(x) factor(x, names(cls))
lakes <- c(phytoplankton = "Phytoplankton", littoral = "Littoral", profundal = "Profundal")
sch <- c(spatial = "Held-out sites", temporal = "Held-out dates", forward = "Forward")

# 1
o <- read_result("moth_observations")
pr <- as.data.frame(data.table::fread(file.path(phase, "results", "moth_pairs.csv.gz")))
rk <- match(o$id, o$id[order(o$site, o$time)]); pr$x <- pmin(rk[pr$a], rk[pr$b]); pr$y <- pmax(rk[pr$a], rk[pr$b])
bounds <- cumsum(table(o$site)); mid <- bounds - table(o$site) / 2
base_m <- function(d) ggplot(d, aes(x, y)) + scale_y_reverse(breaks = as.numeric(mid), labels = names(mid), expand = c(0, 0)) +
  scale_x_continuous(breaks = as.numeric(mid), labels = names(mid), expand = c(0, 0)) + coord_fixed() + labs(x = "Trap (dates ordered within trap)", y = NULL) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 90, vjust = .5, size = 7), axis.text.y = element_text(size = 7))
a <- base_m(pr) + geom_raster(aes(fill = fc(class))) + scale_fill_manual(values = cls[1:3], name = NULL, drop = TRUE) + labs(title = "Comparison type")
b <- base_m(pr) + geom_raster(aes(fill = incidence)) + scale_fill_gradient(low = "#eef4fa", high = "#08306b", name = "Sørensen", limits = c(0, 1)) + labs(title = "Observed dissimilarity")
save(a + b + plot_annotation(caption = "All 39,621 pairs of the 282 observed Finnish moth trap-years. Phase V used the spatial pairs and consecutive temporal pairs only."), "01_dissimilarity_matrix", 11, 6)
# 2
cv <- rbind(read_result("moth_coverage")[, c("dataset", "q", "class", "possible", "drawn")], read_result("lake_coverage")[, c("dataset", "q", "class", "possible", "drawn")])
cv <- subset(cv, q == 2)
cv$dataset <- factor(cv$dataset, c("moths", names(lakes)), c("Moths", lakes))
cv <- rbind(data.frame(cv[c("dataset", "class")], n = cv$possible, what = "Possible pairs"), data.frame(cv[c("dataset", "class")], n = cv$drawn, what = "Used per fit (budget)"))
save(ggplot(cv, aes(n, fc(class), colour = fc(class))) + geom_line(aes(group = class), linewidth = .6, colour = "#b9b7b1") + geom_point(aes(shape = what), size = 3, fill = "white", stroke = 1) +
  geom_text(data = subset(cv, what == "Possible pairs"), aes(label = scales::comma(n)), colour = ink, size = 2.9, vjust = -1.1) + facet_wrap(~dataset, ncol = 2) +
  scale_x_log10(labels = scales::comma, limits = c(400, 3e7)) + scale_shape_manual(values = c("Possible pairs" = 16, "Used per fit (budget)" = 21), name = NULL) +
  scale_colour_manual(values = cls, guide = "none") + labs(x = "Pairs (log scale)", y = NULL, title = "Sampling coverage by comparison type",
  caption = "Equal budgets per class keep temporal comparisons informative although mixed pairs dominate the space. Moth pairs are exhaustive."), "02_sampling_coverage", 9, 5)
# 3
cu <- read_result("lake_curves")
cu$dataset <- factor(cu$dataset, names(lakes), lakes)
l <- rbind(data.frame(cu[c("dataset", "seed", "predictor", "value")], f = cu$position, part = "Position (per community)"), data.frame(cu[c("dataset", "seed", "predictor", "value")], f = cu$spread, part = "Spread (zero is arbitrary)"))
save(ggplot(l, aes(value, f, group = interaction(seed, part), colour = part)) + geom_hline(yintercept = 0, colour = "#b9b7b1", linewidth = .3) + geom_line(linewidth = .6, alpha = .75) +
  facet_grid(dataset ~ predictor, scales = "free") + scale_colour_manual(values = c("#0d6fb8", "#c2541b"), name = NULL) +
  labs(x = "Predictor value", y = "Contribution to the logit", title = "Joint environmental response curves, Swedish lakes",
  caption = "Five combination samples per assemblage. Spread enters as an absolute difference of the signed curve between communities, so only its changes matter."), "03_response_curves", 10, 6.5)
# 4
mod <- c(M1 = "Joint (M1)", M3 = "Joint + type deviations (M3)", M0 = "Separate (M0)", nuisance = "Nuisance only", intercept = "Intercept")
sm <- read_result("sim_joint_summary_scores"); sm <- subset(sm, task == "strict" & class %in% st6_classes & model %in% names(mod) & method != "x")
sm$model <- factor(sm$model, rev(names(mod)), rev(mod)); sm$scenario <- factor(sm$scenario, c("spatial", "temporal", "joint", "null"), c("A Spatial filter", "B Temporal filter", "C Both", "G Null"))
save(ggplot(sm, aes(rmse, model, colour = fc(class))) + geom_point(size = 2.4) + facet_grid(factor(method, names(sch), sch) ~ scenario) +
  scale_colour_manual(values = cls[1:3], name = NULL) + labs(x = "Held-out RMSE of dissimilarity", y = NULL, title = "Prediction by comparison type",
  caption = "Means over 100 independent panels. M0 has no mixed model."), "04_prediction_by_type", 11, 6)
# 5
im <- subset(read_result("sim_joint_summary_importance"), task == "strict" & loss == "mse" & class %in% st6_classes)
im$scenario <- factor(im$scenario, c("spatial", "temporal", "joint", "null"), c("A Spatial filter", "B Temporal filter", "C Both", "G Null"))
p5 <- ggplot(im, aes(mean, factor(feature, c("N2", "N1", "T1", "S1")), colour = fc(class))) + geom_vline(xintercept = 0, colour = "#8d8b85", linewidth = .3) +
  geom_pointrange(aes(xmin = lower, xmax = upper), position = position_dodge(width = .65), size = .25, linewidth = .5) + facet_grid(factor(method, names(sch), sch) ~ scenario) +
  scale_colour_manual(values = cls[1:3], name = NULL) + coord_cartesian(xlim = c(-.5, .75)) + labs(x = "Held-out importance (squared-error skill over nuisance)", y = NULL, title = "Simulated drivers")
li <- subset(read_result("lake_joint_summary_importance"), task == "strict" & loss == "mse" & q == 2 & metric == "incidence" & !geography & class %in% st6_classes)
p5b <- ggplot(li, aes(importance, feature, colour = fc(class))) + geom_vline(xintercept = 0, colour = "#8d8b85", linewidth = .3) +
  geom_pointrange(aes(xmin = min_seed, xmax = max_seed), position = position_dodge(width = .65), size = .25, linewidth = .5) + facet_grid(factor(dataset, names(lakes), lakes) ~ factor(method, names(sch), sch)) +
  scale_colour_manual(values = cls[1:3], name = NULL) + labs(x = "Held-out importance (squared-error skill over nuisance)", y = NULL, title = "Swedish lakes, Sørensen",
  caption = "Simulations: mean and 5–95% range over 100 panels. Lakes: mean and range over five combination samples, pooled over folds. Negative values are retained. Intervals extending past the panel edge are cut at the edge.")
save(p5 / p5b + plot_layout(guides = "collect"), "05_importance_by_type", 11, 10.5)
# 6
sw <- subset(read_result("sim_process_summary_swap"), response %in% c("redistribution", "total_change"))
sw <- rbind(data.frame(sw[c("set", "effect", "method", "response")], skill = sw$skill_without_T, better = sw$beats_nuisance_without, design = "Without T"),
            data.frame(sw[c("set", "effect", "method", "response")], skill = sw$skill_with_T, better = sw$beats_nuisance_with, design = "With T"))
sw$set <- factor(sw$set, c("partners", "random"), c("Partner pairs (unchanged P and S)", "Random pairs"))
save(ggplot(subset(sw, response == "redistribution"), aes(effect, skill, colour = design, shape = design)) + geom_hline(yintercept = 0, colour = "#8d8b85", linewidth = .3) + geom_line(linewidth = .8) + geom_point(size = 2.8) +
  geom_text(aes(label = sprintf("%d%%", round(100 * better)), vjust = ifelse(design == "With T", -1, 2)), size = 3, colour = ink, show.legend = FALSE) +
  facet_grid(factor(method, names(sch), sch) ~ set) + scale_colour_manual(values = c("With T" = "#0d6fb8", "Without T" = "#c2541b"), name = NULL) + scale_shape_discrete(name = NULL) +
  scale_y_continuous(expand = expansion(mult = .2)) + scale_x_continuous(breaks = c(0, .5, 1)) +
  labs(x = "Strength of environmental exposure", y = "Held-out skill for redistribution", title = "Environmental reorganisation experiment",
  caption = "Skill relative to nuisance. Labels give the percentage of 100 panels in which the model beats nuisance."), "06_reorganisation", 9, 6)
# 7
rk <- subset(read_result("sim_process_summary_rank"), mode == "coherent" & design == "with_T" & scenario %in% c("multiple", "expansion", "contraction", "null"))
truth <- c(expansion = "E1", contraction = "E2")
rr <- subset(rk, response %in% names(truth) & feature == truth[response])
rr <- merge(unique(subset(rk, response %in% names(truth))[c("scenario", "effect", "budget", "response")]), rr, all.x = TRUE); rr$share[is.na(rr$share)] <- 0
rr$panel <- ifelse(rr$scenario == "multiple", "All processes active", ifelse(rr$scenario == "null", "Null", "Isolated process"))
rr <- subset(rr, !(panel == "Isolated process" & scenario != response))
ri <- subset(read_result("sim_process_summary_importance"), mode == "coherent" & design == "with_T" & response %in% names(truth) & feature == truth[response] & scenario %in% c("multiple", "expansion", "contraction", "null"))
ri$panel <- ifelse(ri$scenario == "multiple", "All processes active", ifelse(ri$scenario == "null", "Null", "Isolated process"))
ri <- subset(ri, !(panel == "Isolated process" & scenario != response))
f7a <- ggplot(rr, aes(factor(effect), share, colour = response, shape = factor(budget), group = interaction(response, budget))) + geom_hline(yintercept = .25, linetype = 2, colour = "#8d8b85") +
  geom_point(size = 2.8, position = position_dodge(.45)) + facet_grid(. ~ panel, scales = "free_x", space = "free_x") + scale_colour_manual(values = prc, name = NULL) + scale_shape_discrete(name = "Budget") +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent) + labs(x = "Driver effect", y = "True driver ranked first", title = "Recovery of the true predictor")
f7b <- ggplot(ri, aes(factor(effect), mean, colour = response, shape = factor(budget))) + geom_hline(yintercept = 0, colour = "#8d8b85", linewidth = .3) +
  geom_pointrange(aes(ymin = lower, ymax = upper), position = position_dodge(.6), size = .35) + facet_grid(. ~ panel, scales = "free_x", space = "free_x") + scale_colour_manual(values = prc, name = NULL) + scale_shape_discrete(name = "Budget") +
  labs(x = "Driver effect", y = "Held-out importance", caption = "Top: dashed line is chance among four predictors. Bottom: mean and 5–95% range over 100 panels.")
save(f7a / f7b + plot_layout(guides = "collect"), "07_process_recovery", 10, 7.5)
# 8
oq <- rbind(subset(read_result("sim_orders_summary_importance"), scenario == "joint")[, c("q", "method", "task", "class", "loss", "feature", "mean", "lower", "upper")],
  cbind(q = 2, subset(read_result("sim_joint_summary_importance"), scenario == "joint")[, c("method", "task", "class", "loss", "feature", "mean", "lower", "upper")]))
oq <- subset(oq, task == "strict" & loss == "mse" & method %in% c("spatial", "temporal") & class %in% st6_classes & feature %in% c("S1", "T1"))
f8a <- ggplot(oq, aes(factor(q), mean, colour = fc(class))) + geom_hline(yintercept = 0, colour = "#8d8b85", linewidth = .3) + geom_pointrange(aes(ymin = lower, ymax = upper), position = position_dodge(.5), size = .3) +
  facet_grid(feature ~ factor(method, names(sch), sch), scales = "free_y") + scale_colour_manual(values = cls[1:3], name = NULL) + labs(x = "Zeta order q", y = "Held-out importance", title = "Driver importance, scenario C")
os <- DTs <- read_result("sim_orders_support"); os <- aggregate(zero_sharing ~ q + class, subset(os, scenario == "joint"), mean)
f8b <- ggplot(os, aes(factor(q), zero_sharing, colour = fc(class), group = class)) + geom_line(linewidth = .8) + geom_point(size = 2.5) + scale_colour_manual(values = cls[1:3], name = NULL) + labs(x = "Zeta order q", y = "Combinations sharing no taxon", title = "Saturation") + scale_y_continuous(labels = scales::percent)
save(f8a + f8b + plot_layout(widths = c(2, 1), guides = "collect") + plot_annotation(caption = "Mean and 5–95% range over 100 panels. Temporal block widths differ by order, so comparisons along q are descriptive."), "08_higher_orders", 10.5, 5.5)
# 9
g <- subset(read_result("sim_joint_summary_gain"), against == "M0" & task == "strict" & class %in% c("spatial", "temporal"))
g$scenario <- factor(g$scenario, c("null", "joint", "temporal", "spatial"), c("G Null", "C Both", "B Temporal filter", "A Spatial filter"))
f9a <- ggplot(g, aes(mean_ce_gain, scenario, colour = fc(class))) + geom_vline(xintercept = 0, colour = "#8d8b85") + geom_pointrange(aes(xmin = ce_lower, xmax = ce_upper), position = position_dodge(.5), size = .35) +
  facet_wrap(~factor(method, names(sch), sch), scales = "free_x") + scale_colour_manual(values = cls[1:2], name = NULL) + labs(x = "Cross-entropy of M0 minus M1 (right: M1 better)", y = NULL, title = "Simulations")
gl <- subset(read_result("lake_joint_summary_gain"), against == "M0" & task == "strict" & class %in% c("spatial", "temporal") & q == 2 & metric == "incidence" & !geography)
gl$dataset <- factor(gl$dataset, rev(names(lakes)), rev(lakes))
f9b <- ggplot(gl, aes(mean_ce_gain, dataset, colour = fc(class))) + geom_vline(xintercept = 0, colour = "#8d8b85") + geom_pointrange(aes(xmin = ce_lower, xmax = ce_upper), position = position_dodge(.5), size = .35) +
  facet_wrap(~factor(method, names(sch), sch), scales = "free_x") + scale_colour_manual(values = cls[1:2], name = NULL) + labs(x = "Cross-entropy of M0 minus M1 (right: M1 better)", y = NULL, title = "Swedish lakes",
  caption = "Simulations: mean and 5–95% range over panels. Lakes: mean and 5–95% range over folds and combination samples, a description of sensitivity. Same rows for both models.")
save(f9a / f9b + plot_layout(guides = "collect"), "09_previous_vs_corrected", 10, 7)
# 10
lp <- subset(read_result("lake_process_summary_skill"), response %in% c("incidence", "abundance") & outcome %in% names(prc))
lp <- rbind(data.frame(lp[c("dataset", "response", "method", "outcome")], skill = lp$skill_without_T, design = "Without T"), data.frame(lp[c("dataset", "response", "method", "outcome")], skill = lp$skill_with_T, design = "With T"))
lp$dataset <- factor(lp$dataset, names(lakes), lakes)
f10a <- ggplot(lp, aes(skill, factor(outcome, rev(names(prc))), colour = design, shape = design)) + geom_vline(xintercept = 0, colour = "#8d8b85", linewidth = .3) + geom_point(size = 2.3) +
  facet_grid(paste(tools::toTitleCase(response)) + factor(method, names(sch), sch) ~ dataset, scales = "free", space = "free_y") + scale_colour_manual(values = c("With T" = "#0d6fb8", "Without T" = "#c2541b"), name = NULL) + scale_shape_discrete(name = NULL) +
  labs(x = "Held-out skill over nuisance", y = NULL, title = "Environmental prediction of process contributions") + theme(strip.text.y = element_text(angle = 0))
an <- read_result("lake_process_anchored"); an <- subset(an, metric == "abundance"); an <- aggregate(cbind(positive, negative) ~ dataset + process, an, mean); an$dataset <- factor(an$dataset, names(lakes), lakes)
an <- rbind(data.frame(an[1:2], v = an$positive), data.frame(an[1:2], v = -an$negative))
f10b <- ggplot(an, aes(v, factor(process, rev(names(prc))), fill = process)) + geom_col(width = .6) + geom_vline(xintercept = 0, colour = "#8d8b85", linewidth = .3) + facet_wrap(~dataset) + scale_fill_manual(values = prc, guide = "none") +
  labs(x = "Mean change in distance to a fixed earlier community at another lake (relative Bray–Curtis)", y = NULL, title = "Anchored cross-lake attribution, one-year lag",
  caption = "Right bars move away from the historical reference and left bars towards it. This is not regional homogenisation.")
save(f10a / f10b + plot_layout(heights = c(3.4, 1)), "10_lake_attribution", 10, 11.5)
