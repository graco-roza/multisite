# Regenerates figure s7 of the Phase IX plain run with the corrected loss labels (losing an unshared species homogenises; losing a shared species differentiates). Reads the committed result tables only.
source("docs/experimental/spatiotemporal/phase9_bird_monitoring/scripts/common.R"); library(data.table); library(ggplot2); library(patchwork)
fd <- file.path(root9, "figures"); dir.create(fd, showWarnings = FALSE)
cl <- c(spatial = "#2a6fdb", temporal = "#e08a00", mixed = "#9b3fc0"); ink <- "#222222"; mute <- "#6b6b6b"
th <- theme_minimal(base_size = 10, base_family = "Arial") + theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e6e6e6", linewidth = .3), plot.title = element_text(face = "bold", size = 11, colour = ink), plot.subtitle = element_text(colour = mute), strip.text = element_text(face = "bold"), legend.position = "bottom")
save <- function(g, name, w, h) { ggsave(file.path(fd, paste0(name, ".pdf")), g, width = w, height = h, device = cairo_pdf); ggsave(file.path(fd, paste0(name, ".png")), g, width = w, height = h, dpi = 200, bg = "white", device = ragg::agg_png) }
# ---- Fig 7: temporal change (loss and gain, and the four Tatsumi components) ----
lo <- fread(file.path(root9, "results/simple_local.csv")); tt <- fread(file.path(root9, "results/simple_tatsumi.csv"))
tt[, `:=`(lab = factor(component, c("loss_hom", "loss_dif", "gain_hom", "gain_dif"), c("Loss of unshared\nspecies (homogenises)", "Loss of shared\nspecies (differentiates)", "Gain of shared\nspecies (homogenises)", "Gain of unshared\nspecies (differentiates)")), dir = ifelse(mean < 0, "Lowers dissimilarity", "Raises dissimilarity"))]
tc <- ggplot(tt, aes(lab, mean, fill = dir)) + geom_col(width = .65) + geom_hline(yintercept = 0, colour = ink, linewidth = .3) + geom_text(aes(label = sprintf("%+.3f", mean), vjust = ifelse(mean < 0, 1.4, -.4)), size = 3.2, colour = ink) +
  scale_fill_manual(values = c("Lowers dissimilarity" = "#2a6fdb", "Raises dissimilarity" = "#c23b2a"), name = NULL) + scale_y_continuous(expand = expansion(.15)) +
  labs(title = "Year-to-year change between routes: four opposing forces", subtitle = sprintf("Mean effect of one year of change on route-pair dissimilarity.\nThe four nearly cancel: net = %+.4f.", tt$net_change_in_dissimilarity[1]), x = NULL, y = "Mean contribution") + th
lg <- data.table(k = factor(c("Loss", "Gain"), c("Loss", "Gain")), v = c(lo$loss, lo$gain))
lp <- ggplot(lg, aes(k, v)) + geom_col(fill = "#8aa0b8", width = .55) + geom_text(aes(label = sprintf("%.3f", v)), vjust = -.4, size = 3.2) + scale_y_continuous(limits = c(0, .16), expand = expansion(c(0, .05))) +
  labs(title = "Within a route, one year apart", subtitle = "Share of the community lost and gained (q = 2)", x = NULL, y = "Mean fraction") + th
save(lp + tc + plot_layout(widths = c(.7, 1.6)), "s7_change_components", 10, 4.8)
