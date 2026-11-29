source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R"); library(data.table); library(ggplot2); library(patchwork)
for (f in Sys.glob("docs/experimental/spatiotemporal/phase10_phytoplankton/R/*.R")) source(f)
root10 <- "docs/experimental/spatiotemporal/phase10_phytoplankton"; rd <- function(n) fread(file.path(root10, "results", paste0(n, ".csv"))); fd <- file.path(root10, "figures"); dir.create(fd, showWarnings = FALSE)
cl <- c(spatial = "#2a6fdb", temporal = "#e08a00", mixed = "#9b3fc0"); ink <- "#222222"
th <- theme_minimal(base_size = 10, base_family = "Arial") + theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e6e6e6", linewidth = .3), plot.title = element_text(face = "bold", size = 11), plot.subtitle = element_text(colour = "#6b6b6b"), legend.position = "bottom")
lab <- c(log_tp = "Total phosphorus", log_tn = "Total nitrogen", log_colour = "Water colour", ph = "pH")
b <- st10_panel(); s <- st10_input(b); rt <- data.table(s$coords, n = as.vector(table(factor(s$events$site, rownames(s$coords)))))
fin <- sf::st_crop(rnaturalearth::ne_countries(scale = 50, returnclass = "sf"), xmin = 19, xmax = 32, ymin = 59.5, ymax = 70.2)
mp <- ggplot() + geom_sf(data = fin, fill = "#f3f3f1", colour = "#bbbbbb", linewidth = .3) + geom_point(data = rt, aes(longitude, latitude, size = n), colour = "#2a6fdb", alpha = .55) + scale_size_area(max_size = 3.5, name = "Years sampled") +
  coord_sf(xlim = c(19.5, 31.5), ylim = c(59.7, 70)) + labs(title = sprintf("%d lakes, %d lake-years", nrow(rt), nrow(s$events)), subtitle = "SYKE phytoplankton, June–September 1990–2025", x = NULL, y = NULL) + th + theme(legend.position = "right")
fit <- rbind(rd("fit")[q == 2, .(class, v = r2_with_environment, k = "In-sample")], rd("holdout")[check == "Held-out lakes (5-fold)", .(class, v = r2_with_environment, k = "Held-out lakes")], rd("fit")[q == 2, .(class, v = r2_distance_time, k = "Distance and time only (in-sample)")])
fit[, `:=`(class = factor(class, names(cl)), k = factor(k, c("Distance and time only (in-sample)", "In-sample", "Held-out lakes")))]
r2 <- ggplot(fit, aes(class, v, fill = k)) + geom_col(position = position_dodge(.75), width = .7) + geom_text(aes(label = sprintf("%.2f", v)), position = position_dodge(.75), vjust = -.4, size = 3) + scale_fill_manual(values = c("#b9c4d6", "#1c3f80", "#6aa0e0"), name = NULL) +
  scale_y_continuous(limits = c(0, .5), expand = expansion(c(0, .05))) + labs(title = "Share of dissimilarity explained (q = 2)", subtitle = "R² within each comparison type", x = NULL, y = "R²") + th
dr <- rd("drop_one")[q == 2]; dr[, `:=`(predictor = factor(lab[predictor], lab[c("ph", "log_tp", "log_colour", "log_tn")]), class = factor(class, names(cl)))]
dp <- ggplot(dr, aes(predictor, lost_r2_without, fill = class)) + geom_col(position = position_dodge(.75), width = .7) + scale_fill_manual(values = cl, name = NULL) + labs(title = "What is lost without each predictor", subtitle = "Drop in R²; pH is the strongest", x = NULL, y = "Lost R²") + th
pr <- rd("holdout_pairs")[check == "Held-out lakes (5-fold)"]; pr[, class := factor(class, names(cl))]
fv <- ggplot(pr, aes(full, obs)) + geom_bin2d(bins = 26) + geom_abline(linetype = 2, linewidth = .4) + facet_wrap(~class) + scale_fill_gradient(low = "#e4ebf6", high = "#1c3f80", trans = "sqrt", name = "Pairs") + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title = "Held-out lakes: fitted versus observed", subtitle = "Pairs among lakes the fit never saw", x = "Fitted dissimilarity", y = "Observed") + th
tt <- rd("tatsumi"); tt[, lab := factor(component, c("loss_hom", "loss_dif", "gain_hom", "gain_dif"), c("Loss shared", "Loss unshared", "Gain shared", "Gain unshared"))]
tc <- ggplot(tt, aes(lab, mean, fill = mean < 0)) + geom_col(width = .65, show.legend = FALSE) + geom_hline(yintercept = 0, linewidth = .3) + geom_text(aes(label = sprintf("%+.3f", mean), vjust = ifelse(mean < 0, 1.4, -.4)), size = 3) + scale_fill_manual(values = c("TRUE" = "#2a6fdb", "FALSE" = "#c23b2a")) +
  scale_y_continuous(expand = expansion(.2)) + labs(title = "One-year change between lake pairs", subtitle = sprintf("Four components, net %+.3f", tt$net_change_in_dissimilarity[1]), x = NULL, y = "Mean contribution") + th
g <- (mp + r2) / (dp + fv) / (tc + plot_spacer()) + plot_layout(heights = c(1.1, 1, .8))
ggsave(file.path(fd, "phyto_overview.pdf"), g, width = 10, height = 12, device = cairo_pdf); ggsave(file.path(fd, "phyto_overview.png"), g, width = 10, height = 12, dpi = 170, bg = "white", device = ragg::agg_png)
