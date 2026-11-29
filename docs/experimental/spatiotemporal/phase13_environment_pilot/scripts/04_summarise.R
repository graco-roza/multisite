# Across-region summary of the pilot. Region = unit; datasets resampled as clusters (2000 draws). A predictor is informative in a region only if
# its held-out importance is positive and the full model beats the nuisance-only model on held-out loss (skill > 0).
suppressMessages({library(data.table); library(ggplot2)}); R <- "docs/experimental/spatiotemporal/phase13_environment_pilot/results/"; set.seed(13)
i <- fread(paste0(R, "joint_importance.csv")); reg <- fread(paste0(R, "pilot_regions.csv"))[, .(regional_level, dataset_id, realm, taxon, years, sites)]
d <- merge(i[weighting == "balanced" & class %in% c("spatial", "temporal", "mixed")], reg, by = "regional_level"); d[, adj := ifelse(adjust, "geography in nuisance", "geography not in nuisance")]
boot <- function(x, f, B = 2000) { ids <- unique(x$dataset_id); sp <- split(x, x$dataset_id); v <- replicate(B, f(rbindlist(sp[sample(ids, length(ids), TRUE)]))); c(est = f(x), lo = unname(quantile(v, .025, na.rm = TRUE)), hi = unname(quantile(v, .975, na.rm = TRUE))) }
sk <- unique(d[, .(regional_level, dataset_id, realm, q, class, adj, skill)])
s1 <- sk[, { b <- boot(.SD, function(z) mean(z$skill)); .(regions = .N, datasets = uniqueN(dataset_id), mean_skill = b[1], lo = b[2], hi = b[3], median_skill = median(skill), share_positive = mean(skill > 0)) }, .(q, class, adj)]
fwrite(s1, paste0(R, "summary_skill.csv")); print(s1[adj == "geography in nuisance"])
s2 <- d[, { b <- boot(.SD, function(z) mean(z$importance)); .(regions = .N, mean_importance = b[1], lo = b[2], hi = b[3], share_positive = mean(importance > 0)) }, .(q, class, adj, feature)]
fwrite(s2, paste0(R, "summary_importance.csv")); print(s2[adj == "geography in nuisance" & q == 2])
inf <- d[adjust == TRUE, .(informative = importance > 0 & skill > 0), .(regional_level, dataset_id, realm, q, class, feature)]; w <- inf[, .(regions_informative = sum(informative), regions = .N), .(q, class, feature)]; fwrite(w, paste0(R, "regions_informative.csv")); print(w[q == 2])
top <- merge(inf[informative == TRUE & q == 2 & class %in% c("temporal", "mixed")], unique(d[, .(regional_level, q, class, skill)]), by = c("regional_level", "q", "class"))[order(-skill)]
fwrite(top, paste0(R, "informative_regions_q2.csv")); print(top[, .(regional_level = substr(regional_level, 1, 44), realm, class, feature, skill)][1:12])
by_realm <- sk[adj == "geography in nuisance", .(regions = .N, mean_skill = mean(skill), share_positive = mean(skill > 0)), .(realm, class, q)]; fwrite(by_realm, paste0(R, "summary_by_realm.csv")); print(by_realm[q == 2])
HOM <- "#2a6fdb"; cl <- c(spatial = "#2a6fdb", temporal = "#e08a00", mixed = "#9b3fc0")
th <- theme_minimal(base_size = 10, base_family = "Arial") + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10), strip.text = element_text(face = "bold"), legend.position = "bottom")
p1 <- ggplot(sk[adj == "geography in nuisance"], aes(class, skill, colour = class)) + geom_hline(yintercept = 0, colour = "grey50") + geom_jitter(width = .12, size = 1.6, alpha = .7) + stat_summary(fun = mean, geom = "crossbar", width = .5, colour = "black", linewidth = .3) + facet_wrap(~q, labeller = as_labeller(function(x) paste("Order q =", x))) +
  scale_colour_manual(values = cl, guide = "none") + coord_cartesian(ylim = c(-.4, .4)) + labs(title = "Held-out gain of climate over the geography-and-lag model, one point per region", subtitle = "27 regions, 17 datasets; held-out year blocks; negative = worse than nuisance only", x = NULL, y = "Skill") + th
p2 <- ggplot(s2[adj == "geography in nuisance"], aes(class, mean_importance, colour = feature)) + geom_hline(yintercept = 0, colour = "grey50") + geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(.5)) + facet_wrap(~q, labeller = as_labeller(function(x) paste("Order q =", x))) +
  scale_colour_manual(values = c(temperature = "#c2410c", precipitation = "#0f766e"), name = NULL) + labs(title = "Mean predictive importance with study-level 95% interval", x = NULL, y = "Importance") + th
library(patchwork); ragg::agg_png("docs/experimental/spatiotemporal/phase13_environment_pilot/figures/pilot_skill_importance.png", 9, 7, units = "in", res = 200); print(p1 / p2); dev.off()
cairo_pdf("docs/experimental/spatiotemporal/phase13_environment_pilot/figures/pilot_skill_importance.pdf", 9, 7); print(p1 / p2); dev.off()
