source("docs/experimental/spatiotemporal/phase9_bird_monitoring/scripts/common.R"); library(data.table); library(ggplot2); library(patchwork)
rd <- function(n) fread(file.path(root9, "results", paste0(n, ".csv")))
th <- theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"), legend.position = "bottom", plot.title = element_text(face = "bold", size = 10))
save <- function(p, name, w = 7.2, h = 4.6) { for (e in c("pdf", "png")) ggsave(file.path(root9, "figures", paste0(name, ".", e)), p, width = w, height = h, dpi = 300, bg = "white") }
qc <- c(`2` = "#1b6a8a", `3` = "#5a9e6f", `4` = "#d19a2b", `6` = "#a4403f")
pc <- c(temperature = "#a4403f", rainfall = "#1b6a8a", forest = "#3f7d4f", wetland = "#7b6aa6", `built surface` = "#555555")
lab <- c(temp_breed = "temperature", prec_breed = "rainfall", forest = "forest", wetland = "wetland", built = "built surface")
cfg <- c(spatial = "#1b6a8a", temporal = "#5a9e6f", mixed = "#d19a2b")
b <- st9_panel(); ev <- as.data.table(b$events)[complete.cases(b$env)]
# 1 monitoring network
rt <- ev[, .(years = uniqueN(year)), .(routeId, vakio)]; rt <- merge(rt, b$coords[, .(vakio, lat, lon)], by = "vakio")
a <- ggplot(rt, aes(lon, lat, colour = years)) + geom_point(size = 1.1) + scale_colour_viridis_c(option = "D", direction = -1) + coord_quickmap() + labs(title = "Routes and years observed", x = "Longitude", y = "Latitude", colour = "Years") + th
y <- rd("audit_years"); bb <- ggplot(y, aes(year)) + geom_col(aes(y = eligible), fill = "grey75") + geom_line(aes(y = matched_with_previous, colour = "also surveyed the year before"), linewidth = .8) + scale_colour_manual(values = "#a4403f") + labs(title = "Surveys per year and matched support", x = NULL, y = "Routes", colour = NULL) + th
save(a + bb + plot_layout(widths = c(1, 1.3)), "01_monitoring_network", 8, 4.2)
# 2 joint structure
dc <- rd("design_combinations"); dc[, possible := as.numeric(possible)]; dc[, class := factor(class, c("spatial", "temporal", "mixed"))]
a <- ggplot(dc, aes(factor(q), possible, fill = class)) + geom_col(position = "dodge") + scale_y_log10(labels = scales::label_log()) + scale_fill_manual(values = cfg) + labs(title = "Combinations that exist", x = "Order q", y = "Possible combinations", fill = NULL) + th
bb <- ggplot(dc, aes(factor(q), observations_covered, fill = class)) + geom_col(position = "dodge") + scale_fill_manual(values = cfg) + labs(title = "Observations in the sampled combinations", x = "Order q", y = "Share of observations covered", fill = NULL) + th
save(a + bb + plot_layout(guides = "collect") & theme(legend.position = "bottom"), "02_joint_structure", 7.6, 4)
# 3 spatial dissimilarity trajectories
st <- rd("trajectory_static"); dd <- st[component %in% c("turnover", "occupancy"), .(D = mean(dissimilarity), sd = sd(dissimilarity)), .(q, metric, initial)]
save(ggplot(dd, aes(initial, D, colour = factor(q), fill = factor(q))) + geom_ribbon(aes(ymin = D - sd, ymax = D + sd), alpha = .12, colour = NA) + geom_line() + geom_smooth(method = "lm", se = FALSE, linetype = 2, linewidth = .4) +
  facet_wrap(~metric, labeller = as_labeller(c(incidence = "Incidence", relative = "Relative abundance"))) + scale_colour_manual(values = qc) + scale_fill_manual(values = qc) + labs(title = "Spatial dissimilarity among all routes surveyed each year", x = "Year", y = "Mean dissimilarity", colour = "q", fill = "q") + th, "03_spatial_trajectories", 7.4, 3.8)
# 4 turnover and nestedness
tt <- st[component %in% c("turnover", "nestedness", "occupancy", "numerical"), .(mean = mean(mean)), .(q, metric, component, initial)]; tt[, component := factor(component, c("turnover", "nestedness", "occupancy", "numerical"))]
save(ggplot(tt, aes(initial, mean, colour = factor(q))) + geom_line() + facet_wrap(~component, scales = "free_y", nrow = 1) + scale_colour_manual(values = qc) + labs(title = "Turnover and nestedness (incidence); occupancy and numerical shares (relative abundance)", x = "Year", y = "Mean component", colour = "q") + th, "04_turnover_nestedness", 9, 3.4)
# 5 local turnover
la <- rd("local_annual"); ll <- rd("local_by_lag")
a <- ggplot(melt(la[metric == "incidence"], id.vars = c("metric", "initial", "pairs"), measure.vars = c("loss", "gain")), aes(initial, value, colour = variable)) + geom_line() + geom_point(aes(size = pairs), alpha = .6) + scale_colour_manual(values = c(loss = "#a4403f", gain = "#1b6a8a")) + labs(title = "Local annual loss and gain (incidence)", x = "Year of first survey", y = "Mean dissimilarity", colour = NULL, size = "Pairs") + th
bb <- ggplot(melt(ll[metric == "incidence"], id.vars = c("lag", "pairs"), measure.vars = c("loss", "gain")), aes(lag, value, colour = variable)) + geom_line() + geom_point() + scale_colour_manual(values = c(loss = "#a4403f", gain = "#1b6a8a")) + labs(title = "By time between surveys", x = "Years between surveys", y = "Mean dissimilarity", colour = NULL) + th
save(a + bb + plot_layout(guides = "collect") & theme(legend.position = "bottom"), "05_local_turnover", 8.4, 3.8)
# 6 annual components
ma <- rd("matched_annual"); comp <- c("loss_hom", "loss_dif", "gain_hom", "gain_dif")
mm <- melt(ma[metric == "incidence" & q %in% c(2, 4, 6)], id.vars = c("q", "metric", "initial", "rows"), measure.vars = comp)
save(ggplot(mm, aes(initial, value, colour = variable)) + geom_hline(yintercept = 0, linewidth = .2) + geom_line() + facet_wrap(~q, labeller = label_both) +
  scale_colour_manual(values = c(loss_hom = "#1b6a8a", loss_dif = "#a4403f", gain_hom = "#5a9e6f", gain_dif = "#d19a2b"), labels = c("loss homogenisation", "loss differentiation", "gain homogenisation", "gain differentiation")) +
  labs(title = "Matched annual change in dissimilarity, four components (incidence)", x = "Year of first survey", y = "Mean component", colour = NULL) + th + guides(colour = guide_legend(nrow = 2)), "06_annual_components", 8.4, 3.8)
# 7 incidence versus abundance
tn <- rd("trend_network")
a <- ggplot(melt(ma[q == 2], id.vars = c("q", "metric", "initial", "rows"), measure.vars = comp), aes(initial, value, colour = metric, linetype = metric)) + geom_line() + facet_wrap(~variable, nrow = 1) + scale_colour_manual(values = c(incidence = "#1b6a8a", relative = "#a4403f")) + labs(title = "Components at q = 2", x = "Year", y = "Mean component", colour = NULL, linetype = NULL) + th
bb <- ggplot(tn, aes(factor(q), slope, colour = metric)) + geom_hline(yintercept = 0, linewidth = .2) + geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(.4)) + scale_colour_manual(values = c(incidence = "#1b6a8a", relative = "#a4403f")) + labs(title = "Network trend in spatial dissimilarity per year (95% interval)", x = "Order q", y = "Slope", colour = NULL) + th
save(a / bb, "07_incidence_vs_abundance", 7.6, 6)
heat <- function(d, x, y, title, facet = NULL) { p <- ggplot(d, aes(.data[[x]], .data[[y]], fill = importance)) + geom_tile(colour = "white") + geom_text(aes(label = sprintf("%.2f", importance)), size = 2.4) +
  scale_fill_gradient2(low = "#a4403f", mid = "white", high = "#1b6a8a", midpoint = 0, name = "Importance") + labs(title = title, x = NULL, y = NULL) + th + theme(axis.text.x = element_text(angle = 30, hjust = 1)); if (!is.null(facet)) p <- p + facet_grid(facet, scales = "free_y", space = "free_y"); p }
I <- rd("importance"); I <- I[reorganisation == FALSE]; I[, feature := ifelse(feature %in% names(lab), lab[feature], feature)]; I[, qf := factor(q)]
# 8 importance by configuration
j <- I[task == "joint" & scheme == "predictor" & adjust & validation == "temporal" & component %in% c("spatial", "temporal", "mixed")]; j[, component := factor(component, c("spatial", "temporal", "mixed"))]
save(heat(j, "feature", "qf", "Joint model: held-out importance by comparison configuration (geography-adjusted)", component ~ metric) + ylab("Order q"), "08_importance_by_configuration", 8, 7)
# 9 importance across orders
s <- I[task == "static" & scheme == "predictor" & adjust & validation == "temporal" & component %in% c("turnover", "nestedness", "occupancy", "numerical")]
d <- I[task == "dynamic" & scheme == "predictor" & adjust & validation == "temporal" & lag == 1 & model == "independent" & component != "total"]; d[, component := factor(component, comp)]
a <- heat(s, "feature", "qf", "Spatial turnover and nestedness", component ~ metric) + ylab("Order q"); bb <- heat(d, "feature", "qf", "Annual four components", component ~ metric) + ylab("Order q")
save(a | bb, "09_importance_across_orders", 12, 7.5)
# 10 position versus spread, initial versus change
ty <- I[scheme == "type" & adjust & validation == "temporal" & (is.na(lag) | lag == 1) & ((task == "joint" & component %in% c("spatial", "temporal", "mixed")) | task == "static" | (task == "dynamic" & model == "independent" & component != "total"))]
ty[, row := paste(ifelse(metric == "abundance", "relative", metric), component)]; ty <- ty[q %in% c(2, 6)]
save(heat(ty, "feature", "row", "Position versus spread, and initial state versus change (held-out Shapley)", q ~ task) + facet_grid(q ~ task, scales = "free", space = "free") + theme(strip.text.y = element_text(angle = 0)), "10_position_vs_spread", 10, 9.5)
# 11 observed responses (binned); fitted I-spline response curves are not exported by the Phase VIII validation routine
s2 <- st9_input(b); p <- s2$p; zs <- st8_data(p, 2L, "spatial", "incidence", 1024L, seed = 811); pairs <- data.table(i = zs$a[, 1], j = zs$a[, 2], T = zs$phi[, 1], N = zs$phi[, 2])
curve <- rbindlist(lapply(colnames(p$env), function(v) { x <- p$env[, v]; d <- data.table(v = v, dist = abs(x[pairs$i] - x[pairs$j]), T = pairs$T, N = pairs$N); d[, bin := cut(dist, unique(quantile(dist, seq(0, 1, .1))), include.lowest = TRUE)]; d[, .(dist = mean(dist), T = mean(T), N = mean(N)), .(v, bin)] }))
curve[, v := lab[v]]; write9(curve, "response_curves_observed")
save(ggplot(melt(curve, id.vars = c("v", "bin", "dist")), aes(dist, value, colour = variable)) + geom_line() + geom_point(size = 1) + facet_wrap(~v, scales = "free_x") + scale_colour_manual(values = c(T = "#1b6a8a", N = "#d19a2b"), labels = c(T = "turnover", N = "nestedness")) +
  labs(title = "Observed responses: spatial pairs (q = 2) binned by predictor difference", x = "Absolute difference between the two routes", y = "Mean component", colour = NULL) + th, "11_response_curves", 8.4, 5.2)
# 12 geography adjusted versus unadjusted
g <- I[scheme == "predictor" & validation == "temporal" & (is.na(lag) | lag == 1), .(task, metric, q, component, model, feature, adjust, importance)]
g <- dcast(g, task + metric + q + component + model + feature ~ adjust, value.var = "importance", fun.aggregate = function(x) x[1]); setnames(g, c("TRUE", "FALSE"), c("adj", "unadj"))
g <- g[(task == "joint" & component %in% c("spatial", "temporal", "mixed")) | task == "static" | (task == "dynamic" & model == "independent" & component != "total")]
save(ggplot(g, aes(unadj, adj, colour = feature)) + geom_abline(linetype = 2, linewidth = .3) + geom_hline(yintercept = 0, linewidth = .2) + geom_vline(xintercept = 0, linewidth = .2) + geom_point(alpha = .6, size = 1.1) + facet_wrap(~task) + scale_colour_manual(values = pc) + labs(title = "Importance without and with geographical terms", x = "Without geography", y = "With geography", colour = NULL) + th, "12_geography_adjustment", 8.4, 3.8)
# 13 held-out performance
pf <- rd("performance"); pp <- pf[scheme == "predictor" & adjust & seed == 1 & reorganisation == FALSE & (is.na(lag) | lag == 1) & validation %in% c("temporal", "held_site") & ((task == "dynamic" & model == "independent" & component != "total") | (task == "static" & component != "total") | (task == "joint" & component %in% c("spatial", "temporal", "mixed")) | (task == "local" & component != "total"))]
pp[, what := paste(task, component)]; pp[, lab := sprintf("%.2f", skill)]
save(ggplot(pp, aes(factor(q), what, fill = skill)) + geom_tile(colour = "white") + geom_text(aes(label = lab), size = 2.2) + facet_grid(validation ~ metric) + scale_fill_gradient2(low = "#a4403f", mid = "white", high = "#1b6a8a", midpoint = 0, limits = c(-.3, .5), oob = scales::squish, name = "Skill over nuisance-only") +
  labs(title = "Held-out improvement over nuisance-only models", x = "Order q", y = NULL) + th, "13_model_performance", 8, 8)
cat("figures done\n")
