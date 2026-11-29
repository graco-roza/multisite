library(data.table); library(ggplot2); library(patchwork); R <- "docs/experimental/spatiotemporal/simulation_homogenisation"
r <- fread(file.path(R, "results/simulation_runs.csv"))[lag == 10]
lv <- c("stationary", "homogenising_gain", "specialist_decline", "differentiating"); nm <- c("Stationary", "Generalists spread\n(homogenising)", "Specialists decline", "Niches narrow\n(differentiating)")
r[, w := factor(world, lv, nm)]; ink <- "#222222"
th <- theme_minimal(base_size = 10, base_family = "Arial") + theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e6e6e6", linewidth = .3), plot.title = element_text(face = "bold", size = 11), plot.subtitle = element_text(colour = "#6b6b6b"), legend.position = "bottom")
tr <- r[, .(truth = mean(true_trend_per_decade), est = mean(net_change), lo = min(net_change), hi = max(net_change)), w]
a <- ggplot(tr, aes(w)) + geom_hline(yintercept = 0, linewidth = .3) + geom_col(aes(y = truth, fill = "True change in dissimilarity"), width = .35, position = position_nudge(-.2)) + geom_col(aes(y = est, fill = "Net change recovered by the accounting"), width = .35, position = position_nudge(.2)) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = .1, position = position_nudge(.2)) + scale_fill_manual(values = c("True change in dissimilarity" = "#b9c4d6", "Net change recovered by the accounting" = "#1c3f80"), name = NULL) +
  labs(title = "Does the net change recover a known direction?", subtitle = "Change in between-site dissimilarity per decade; bars show truth vs estimate (range over 10 simulations)", x = NULL, y = "Change in dissimilarity") + th
cm <- melt(r[, .(w, `Loss of shared` = loss_hom, `Loss of unshared` = loss_dif, `Gain of shared` = gain_hom, `Gain of unshared` = gain_dif)], id.vars = "w"); cm <- cm[, .(v = mean(value)), .(w, variable)]
b <- ggplot(cm, aes(variable, v, fill = v < 0)) + geom_col(width = .65, show.legend = FALSE) + geom_hline(yintercept = 0, linewidth = .3) + facet_wrap(~w, nrow = 1) + scale_fill_manual(values = c("TRUE" = "#2a6fdb", "FALSE" = "#c23b2a")) +
  labs(title = "The four components change with the process", subtitle = "Gain of shared species is far stronger when generalists spread; it weakens and loss of unshared grows when niches narrow", x = NULL, y = "Mean contribution") + th + theme(axis.text.x = element_text(angle = 30, hjust = 1))
g <- a / b + plot_layout(heights = c(1, 1)); fd <- file.path(R, "figures")
ggsave(file.path(fd, "simulation_recovery.pdf"), g, width = 9.5, height = 8, device = cairo_pdf); ggsave(file.path(fd, "simulation_recovery.png"), g, width = 9.5, height = 8, dpi = 180, bg = "white", device = ragg::agg_png)
print(tr)
