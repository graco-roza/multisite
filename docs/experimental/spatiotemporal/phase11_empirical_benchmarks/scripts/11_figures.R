# Figures 1-10 for the Phase XI benchmark. Homogenisation is blue and differentiation is amber in every figure. Dataset C panels are marked unavailable.
suppressMessages({library(ggplot2); library(data.table); library(patchwork)})
R <- "docs/experimental/spatiotemporal/phase11_empirical_benchmarks/results/"; Fg <- "docs/experimental/spatiotemporal/phase11_empirical_benchmarks/figures/"
dir.create(Fg, showWarnings = FALSE); HOM <- "#2a6fdb"; DIF <- "#e08a00"; GREY <- "#6b7280"
th <- theme_minimal(base_size = 10, base_family = "Arial") + theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 10), strip.text = element_text(face = "bold"), legend.position = "bottom")
rd <- function(f) if (file.exists(paste0(R, f))) fread(paste0(R, f)) else NULL
save <- function(p, n, w, h) { ragg::agg_png(paste0(Fg, n, ".png"), w, h, units = "in", res = 200); print(p); dev.off(); cairo_pdf(paste0(Fg, n, ".pdf"), w, h); print(p); dev.off() }
na_panel <- function(t) ggplot() + annotate("text", x = 0, y = 0, label = "Not available:\nthe Dryad files for dataset C\nwere not obtained", size = 3.3, colour = GREY) + labs(title = t) + theme_void(base_family = "Arial") + theme(plot.title = element_text(face = "bold", size = 10))
comp_lab <- c(loss_hom = "Loss, homogenises", gain_hom = "Gain, homogenises", loss_dif = "Loss, differentiates", gain_dif = "Gain, differentiates")
comp_col <- c(loss_hom = HOM, gain_hom = "#79a6ee", loss_dif = DIF, gain_dif = "#f2bd66")
# Figure 1: overview
raw <- Sys.getenv("ST11_DIR"); pan <- readRDS(file.path(raw, "A_panel_hauls.rds")); h <- pan$hauls
f1a <- ggplot(unique(h[, c("StatRec", "Year", "band_lat")]), aes(Year, reorder(StatRec, band_lat))) + geom_tile(fill = HOM, alpha = .8, width = .9, height = .8) + labs(title = "A  Fish: 35 rectangles by year", x = NULL, y = "ICES rectangle (south to north)") + th + theme(axis.text.y = element_blank())
bs <- fread(paste0(R, "B_region_components.csv"))[q == 2]; b <- st11_birds <- NULL
bxy <- read.csv(file.path(raw, "B_archive/GCBcode/Datafiles/Centroids_10.csv")); bm <- merge(bs, bxy, by.x = "region", by.y = "grid"); bm$net <- bm$D1 - bm$D0
f1b <- ggplot(bm, aes(xcoord, ycoord, colour = net)) + geom_point(size = .5) + scale_colour_gradient2(low = HOM, mid = "grey90", high = DIF, midpoint = 0, name = "Change in dissimilarity\n(q = 2)") + coord_equal() + labs(title = "B  Birds: 2,291 regions", x = NULL, y = NULL) + th + theme(axis.text = element_blank(), legend.key.width = unit(.6, "in"))
save(f1a + f1b + na_panel("C  Lake macrophytes") + plot_layout(widths = c(1.2, 1, .7)), "fig01_dataset_overview", 11, 4.6)
# Figure 2: published versus reproduced
ya <- fread(paste0(R, "A_band_similarity_by_year.csv")); pa <- fread(paste0(R, "A_published_vs_reproduced.csv"))
f2a <- ggplot(ya, aes(year, jacc_sim)) + geom_point(colour = DIF) + geom_smooth(method = "lm", se = TRUE, colour = DIF, fill = DIF, alpha = .15, linewidth = .7) +
  annotate("text", x = 2013, y = max(ya$jacc_sim), hjust = 1, vjust = 1, size = 3, label = "Published: similarity rises (r2 = 0.42)\nReproduced here: similarity falls", colour = "grey20") + labs(title = "A  Fish: mean pairwise Jaccard similarity of 9 latitude bands", x = NULL, y = "Jaccard similarity") + th
bc <- fread(paste0(R, "B_published_vs_reproduced.csv"))
pubc <- fread(file.path(raw, "B_archive/GCBcode/Datafiles/data_30km.csv"))
src <- source("docs/experimental/spatiotemporal/phase11_empirical_benchmarks/R/bird_input.R"); bb <- st11_birds_load(); reg <- st11_regions(bb$xy)
rep_ <- function(P1, P2) { r <- t(sapply(seq_along(reg), function(i) if (length(reg[[i]]) < 2) rep(NA_real_, 10) else st11_ecopart_multi(P1[reg[[i]], , drop = FALSE], P2[reg[[i]], , drop = FALSE]))); data.frame(grid = bb$grid, BetaCha = r[, "BetaT2"] - r[, "BetaT1"]) }
sc2 <- rbind(cbind(rep_(bb$pa1_file_order, bb$pa2_file_order), variant = "As archived (rows by position)"), cbind(rep_(bb$pa1, bb$pa2), variant = "Aligned by hectad name"))
sc2 <- merge(sc2, data.frame(grid = pubc$grid, pub = pubc$BetaT2 - pubc$BetaT1)); sc2$variant <- factor(sc2$variant, unique(sc2$variant))
f2b <- ggplot(sc2, aes(pub, BetaCha)) + geom_abline(colour = GREY, linetype = 2) + geom_point(alpha = .25, size = .6, colour = HOM) + facet_wrap(~variant) + labs(title = "B  Birds: regional change in Whittaker beta, published archive vs reproduced", x = "Published (data_30km.csv)", y = "Reproduced") + coord_equal() + th
save(f2a / f2b / na_panel("C  Lake macrophytes: no reproduction") + plot_layout(heights = c(1, 1.1, .35)), "fig02_published_vs_reproduced", 8.5, 9.5)
# Figure 3: spatial trajectories
ta <- fread(paste0(R, "A_spatial_trajectory.csv")); ta$q <- factor(ta$q)
f3a <- ggplot(ta[support == "all"], aes(year, D, colour = q)) + geom_line(linewidth = .5) + geom_smooth(method = "lm", se = FALSE, linewidth = .8, linetype = 2) + facet_wrap(~metric, scales = "free_y") + scale_colour_viridis_d(end = .85, name = "Order q") + labs(title = "A  Fish: spatial dissimilarity between rectangles (dashed = trend)", x = NULL, y = "Dissimilarity") + th
tr <- fread(paste0(R, "A_spatial_trend.csv")); tr$q <- factor(tr$q)
f3b <- ggplot(tr, aes(q, slope_per_decade, colour = support, shape = metric)) + geom_hline(yintercept = 0, colour = GREY) + geom_pointrange(aes(ymin = slope_per_decade - 2 * se_per_decade, ymax = slope_per_decade + 2 * se_per_decade), position = position_dodge(.6)) +
  scale_colour_manual(values = c(all = DIF, matched = "#8a5a00"), name = "Support") + labs(title = "A  Trend per decade (+/- 2 SE; positive = differentiation)", x = "Order q", y = "Change per decade", shape = "Metric") + th
bch <- fread(paste0(R, "B_change_components.csv"))[alignment == "by_name"]; bch$q <- factor(bch$q)
f3c <- ggplot(melt(bch[, .(q, `1990s` = D0, `2010s` = D1)], "q"), aes(q, value, fill = variable)) + geom_col(position = position_dodge(.7), width = .6) + scale_fill_manual(values = c(`1990s` = "#8aa7d6", `2010s` = HOM), name = NULL) + labs(title = "B  Birds: regional dissimilarity at the two atlas periods", x = "Order q", y = "Mean regional dissimilarity") + th
save(f3a / (f3b | f3c | na_panel("C")) + plot_layout(heights = c(1, 1)), "fig03_spatial_trajectories", 11, 8)
# Figure 4: four components
ca <- fread(paste0(R, "A_change_components.csv"))[metric == "incidence" & lag == 10, .(dataset = "A  Fish, 10-year contrasts", q, loss_hom, gain_hom, loss_dif, gain_dif)]
cb <- bch[, .(dataset = "B  Birds, 1990 to 2010", q = as.integer(as.character(q)), loss_hom, gain_hom, loss_dif, gain_dif)]
cm <- melt(rbind(ca, cb), c("dataset", "q"), variable.name = "component"); cm$component <- factor(cm$component, names(comp_lab))
f4 <- ggplot(cm, aes(factor(q), value, fill = component)) + geom_hline(yintercept = 0, colour = "grey30") + geom_col(position = position_dodge(.8), width = .75) + facet_wrap(~dataset) +
  scale_fill_manual(values = comp_col, labels = comp_lab, name = NULL) + labs(x = "Order q", y = "Mean contribution to the change in dissimilarity") + th
save(f4 + na_panel("C  Macrophytes") + plot_layout(widths = c(2.2, .6)), "fig04_dynamic_components", 10, 4.6)
# Figure 5: importance for spatial, temporal and mixed dissimilarity (fish, adjusted for geography)
ji <- fread(paste0(R, "A_joint_importance.csv"))[weighting == "balanced" & class %in% c("spatial", "temporal", "mixed")]
ji$adjust <- ifelse(ji$adjust, "Adjusted for geography", "Not adjusted"); ji$method <- ifelse(ji$method == "temporal", "Held-out year blocks", "Held-out site blocks")
f5 <- ggplot(ji, aes(factor(q), importance, fill = feature)) + geom_hline(yintercept = 0, colour = GREY) + geom_col(position = position_dodge(.8), width = .75) + facet_grid(adjust + method ~ class) +
  scale_fill_manual(values = c(sst = "#c2410c", log_depth = "#0f766e"), labels = c(sst = "Sea temperature", log_depth = "Depth"), name = NULL) + labs(title = "A  Fish: held-out predictive Shapley importance (negative values kept)", x = "Order q", y = "Importance") + th
save(f5, "fig05_importance_spatial_temporal_mixed", 9, 7)
# Figure 6: importance of the homogenisation and differentiation components
ia <- fread(paste0(R, "A_importance.csv"))[task == "dynamic" & validation == "temporal" & adjust == TRUE & metric == "incidence" & model == "independent" & component %in% names(comp_lab)]
ia$component <- factor(ia$component, names(comp_lab)); ia$kind <- ifelse(grepl("hom", ia$component), "Homogenising components", "Differentiating components")
f6a <- ggplot(ia, aes(factor(q), importance, fill = feature)) + geom_hline(yintercept = 0, colour = GREY) + geom_col(position = position_dodge(.8), width = .75) + facet_wrap(~component, labeller = as_labeller(comp_lab), nrow = 1) +
  scale_fill_manual(values = c(sst = "#c2410c", log_depth = "#0f766e"), labels = c(sst = "Sea temperature", log_depth = "Depth"), name = NULL) + labs(title = "A  Fish: held-out year blocks, geography in the nuisance set", x = "Order q", y = "Importance") + th
bi <- rd("B_regression_importance.csv")
if (!is.null(bi)) { bi <- bi[scheme == "theme" & adjust == TRUE & model == "independent" & component %in% names(comp_lab)]; bi$component <- factor(bi$component, names(comp_lab))
  f6b <- ggplot(bi, aes(factor(q), importance, fill = feature)) + geom_hline(yintercept = 0, colour = GREY) + geom_col(position = position_dodge(.8), width = .75) + facet_wrap(~component, labeller = as_labeller(comp_lab), nrow = 1) +
    scale_fill_manual(values = c(climate = "#c2410c", land_cover = "#15803d"), labels = c(climate = "Regional climate change", land_cover = "Regional land-cover change"), name = NULL) + labs(title = "B  Birds: held-out region blocks, regional change predictors", x = "Order q", y = "Importance") + th
} else f6b <- na_panel("B  Birds regression not available")
save(f6a / f6b / na_panel("C  Macrophytes"), "fig06_importance_components", 10, 8.5)
# Figure 7: position versus spread
ps <- rd("A_position_spread_importance.csv")
if (!is.null(ps)) { d7 <- ps[task == "dynamic" & validation == "temporal" & adjust == TRUE & model == "independent" & metric == "incidence"]; d7$component <- factor(d7$component, names(comp_lab))
  d7 <- d7[!is.na(component)]; d7$feature <- factor(d7$feature, c("initial_position", "initial_spread", "change_position", "change_spread"), c("Initial position", "Initial spread", "Change in position", "Change in spread"))
  f7 <- ggplot(d7, aes(factor(q), importance, fill = feature)) + geom_hline(yintercept = 0, colour = GREY) + geom_col(position = position_dodge(.8), width = .75) + facet_wrap(~component, labeller = as_labeller(comp_lab), nrow = 1) +
    scale_fill_manual(values = c("#1d4e89", "#7aa5d2", "#b45309", "#f0b46c"), name = NULL) + labs(title = "A  Fish: environmental position versus spread, initial state versus change (held-out year blocks)", x = "Order q", y = "Importance") + th
  save(f7, "fig07_position_spread", 10, 4.4) }
# Figure 8: incidence versus relative abundance
ra <- fread(paste0(R, "A_change_components.csv"))[lag == 10]; ra$q <- factor(ra$q)
f8a <- ggplot(tr, aes(q, slope_per_decade, colour = metric)) + geom_hline(yintercept = 0, colour = GREY) + geom_pointrange(data = tr[support == "all"], aes(ymin = slope_per_decade - 2 * se_per_decade, ymax = slope_per_decade + 2 * se_per_decade), position = position_dodge(.4)) +
  scale_colour_manual(values = c(incidence = "#374151", relative = "#a21caf"), labels = c(incidence = "Incidence", relative = "Relative abundance"), name = NULL) + labs(title = "Spatial dissimilarity trend per decade", x = "Order q", y = "Change per decade") + th
f8b <- ggplot(melt(ra[, .(q, metric, Homogenisation = gross_hom, Differentiation = gross_dif)], c("q", "metric")), aes(q, value, fill = variable)) + geom_col(position = position_dodge(.75), width = .7) + facet_wrap(~metric, labeller = as_labeller(c(incidence = "Incidence", relative = "Relative abundance"))) +
  scale_fill_manual(values = c(Homogenisation = HOM, Differentiation = DIF), name = NULL) + labs(title = "Gross homogenisation and differentiation (10-year contrasts)", x = "Order q", y = "Mean gross contribution") + th
save(f8a + f8b + plot_layout(widths = c(1, 1.5)), "fig08_fish_incidence_vs_abundance", 10.5, 4.3)
# Figure 9: held-out skill
sk <- unique(rbind(ia[, .(dataset = "A  Fish, components", q, skill = skill, what = component)], ji[adjust == "Adjusted for geography" & method == "Held-out year blocks", .(dataset = "A  Fish, dissimilarity", q, skill = skill, what = class)]))
if (!is.null(bi)) sk <- rbind(sk, unique(bi[, .(dataset = "B  Birds, components", q, skill = skill, what = component)]))
sk$what <- as.character(sk$what)
f9 <- ggplot(sk, aes(factor(q), skill, colour = what)) + geom_hline(yintercept = 0, colour = GREY) + geom_point(size = 2, position = position_dodge(.5)) + facet_wrap(~dataset, nrow = 1) + labs(title = "Held-out improvement of the full model over the geography-and-lag nuisance model (negative = worse)", x = "Order q", y = "Skill (1 - loss ratio)", colour = NULL) + th
save(f9, "fig09_heldout_skill", 11, 4.4)
# Figure 10: benchmark recovery at four levels
lv <- data.table(level = rep(c("1  Mathematical recovery\n(identity, signs, valid responses)", "2  Ecological recovery\n(agrees with the published finding)", "3  Environmental recovery\n(held-out gain, published drivers)", "4  Added value\n(beyond the pairwise original)"), 3),
  dataset = rep(c("A  Fish\n(Magurran 2015)", "B  Birds\n(Wayman 2024)", "C  Macrophytes\n(Lindholm 2019)"), each = 4),
  status = c("Met", "Not met", "Not met", "Met",   "Met", "Partly", "Not met", "Partly",   rep("Not assessed", 4)),
  note = c("identity 3e-16;\nsigns hold", "published rise in\nsimilarity not\nreproduced; ST-MS-GDUM\nfinds the reverse", "temperature skill\nnegative; depth leads", "gross hom. and dif.\nboth ~0.2; order and\nabundance differ",
           "identity 1e-15;\nsigns hold", "colonisation drives\nhomogenisation and\ngeneralists: yes.\nExtirpation drives\ndifferentiation: no", "gain components\nskill < 0; total ~ 0", "gross hom. rises\nwith order; species\nand quartile parts",
           "files not\nobtained", "files not\nobtained", "files not\nobtained", "files not\nobtained"))
lv$level <- factor(lv$level, rev(unique(lv$level))); lv$status <- factor(lv$status, c("Met", "Partly", "Not met", "Not assessed"))
f10 <- ggplot(lv, aes(dataset, level, fill = status)) + geom_tile(colour = "white", linewidth = 1.2) + geom_text(aes(label = paste0(status, "\n", note)), size = 2.7, lineheight = .9) +
  scale_fill_manual(values = c(Met = "#a7d7b4", Partly = "#f3e2a0", `Not met` = "#f2b8b0", `Not assessed` = "#e5e7eb"), name = NULL) + labs(title = "Benchmark recovery at four levels, and what the model could not do", x = NULL, y = NULL) + th + theme(panel.grid = element_blank(), axis.text.x = element_text(face = "bold"))
save(f10, "fig10_benchmark_recovery", 10.5, 7)
