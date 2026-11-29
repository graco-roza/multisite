# Figures and tables that explain the plain run (09_simple_run.R). One in-sample fit at q = 2; nothing held out.
source("docs/experimental/spatiotemporal/phase9_bird_monitoring/scripts/common.R"); library(data.table); library(ggplot2); library(patchwork)
fd <- file.path(root9, "figures"); dir.create(fd, showWarnings = FALSE)
cl <- c(spatial = "#2a6fdb", temporal = "#e08a00", mixed = "#9b3fc0"); ink <- "#222222"; mute <- "#6b6b6b"
th <- theme_minimal(base_size = 10, base_family = "Arial") + theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#e6e6e6", linewidth = .3), plot.title = element_text(face = "bold", size = 11, colour = ink), plot.subtitle = element_text(colour = mute), strip.text = element_text(face = "bold"), legend.position = "bottom")
save <- function(g, name, w, h) { ggsave(file.path(fd, paste0(name, ".pdf")), g, width = w, height = h, device = cairo_pdf); ggsave(file.path(fd, paste0(name, ".png")), g, width = w, height = h, dpi = 200, bg = "white", device = ragg::agg_png) }
lab <- c(temp_breed = "Breeding temperature", prec_breed = "Breeding rainfall", forest = "Forest cover", wetland = "Wetland cover", built = "Built surface")
unit <- c(temp_breed = "°C", prec_breed = "log rainfall", forest = "fraction", wetland = "fraction", built = "log surface")

b <- st9_panel(); s <- st9_input(b); p <- s$p; xy <- s$coords[p$sites, , drop = FALSE]; vars <- colnames(p$env)
opt <- st6_options(coords = xy, geo = "haversine", curvature = TRUE, lag_by_type = TRUE); all <- seq_len(nrow(p$x))
hav <- function(a, b) { r <- pi / 180; d <- sin((a[, 1] - b[, 1]) * r / 2)^2 + cos(a[, 1] * r) * cos(b[, 1] * r) * sin((a[, 2] - b[, 2]) * r / 2)^2; 12742 * asin(sqrt(d)) }

# ---- Fit once at q = 2 and keep observed and fitted values for the sampled pairs ----
d <- st6_fold_data(p, list(train = all, test = all), 2L, "incidence", vars, 2000L, 2000L, 1L, opt); z <- d$tr; a <- d$a; i <- st6_valid(z, a)
nuis <- with(a$columns, name[group == "nuisance"])
f_full <- st6_fit(z, a, .01, with(a$columns, name)); f_nuis <- st6_fit(z, a, .01, nuis)
pr <- data.table(class = z$class[i], obs = z$y[i], full = st6_predict(f_full, a)[i], nuisance = st6_predict(f_nuis, a)[i], a = z$idx[i, 1], b = z$idx[i, 2])
ev <- function(v) abs(p$env[pr$a, v] - p$env[pr$b, v])
for (v in vars) set(pr, j = v, value = ev(v))
pr[, km := hav(xy[p$records$site[a], ], xy[p$records$site[b], ])]
pr[, dyr := abs(p$records$time[a] - p$records$time[b])]
write9(pr[, !c("a", "b")], "simple_pairs_q2")
r2 <- function(o, f) 1 - sum((o - f)^2) / sum((o - mean(o))^2)
wr <- rbindlist(lapply(c(2L, 4L), function(qq) { dq <- st6_fold_data(p, list(train = all, test = all), qq, "incidence", vars, 2000L, 2000L, 1L, opt); zq <- dq$tr; aq <- dq$a; iq <- st6_valid(zq, aq)
  fa <- st6_predict(st6_fit(zq, aq, .01, aq$columns$name), aq)[iq]; fn <- st6_predict(st6_fit(zq, aq, .01, with(aq$columns, name[group == "nuisance"])), aq)[iq]; o <- zq$y[iq]; cc <- zq$class[iq]
  data.table(q = qq, class = levels(droplevels(cc)), mean_dissimilarity = as.vector(tapply(o, cc, mean)), r2_distance_time = sapply(levels(droplevels(cc)), function(k) r2(o[cc == k], fn[cc == k])), r2_with_environment = sapply(levels(droplevels(cc)), function(k) r2(o[cc == k], fa[cc == k]))) }))
write9(wr, "simple_within_class_r2")

# ---- Fig 1: how the model sees the data (schematic of the three comparison types) ----
set.seed(3); g <- CJ(route = 1:6, year = 1:8); g[, on := runif(.N) < .75]
ex <- data.table(type = factor(c("Spatial", "Temporal", "Mixed"), levels = c("Spatial", "Temporal", "Mixed")), x1 = c(2, 3, 4), y1 = c(1, 6, 1), x2 = c(2, 7, 8), y2 = c(4, 6, 4))
sch <- ggplot() + geom_point(data = g[on == TRUE], aes(year, route), colour = "#c9c9c9", size = 3) +
  geom_segment(data = ex, aes(x = x1, y = y1, xend = x2, yend = y2, colour = type), linewidth = 1, arrow = arrow(ends = "both", length = unit(.1, "in"))) +
  geom_point(data = ex, aes(x1, y1, colour = type), size = 4) + geom_point(data = ex, aes(x2, y2, colour = type), size = 4) +
  annotate("text", x = 2.2, y = 2.5, label = "Spatial:\nsame year,\ndifferent routes", hjust = 0, colour = cl[["spatial"]], size = 3.2, fontface = "bold", lineheight = .9) +
  annotate("text", x = 5, y = 6.45, label = "Temporal: same route, different years", colour = cl[["temporal"]], size = 3.2, fontface = "bold") +
  annotate("text", x = 4.3, y = 3.6, label = "Mixed:\ndifferent route\nand year", hjust = 0, colour = cl[["mixed"]], size = 3.2, fontface = "bold", lineheight = .9) +
  scale_colour_manual(values = c(Spatial = cl[["spatial"]], Temporal = cl[["temporal"]], Mixed = cl[["mixed"]]), guide = "none") +
  scale_x_continuous(breaks = 1:8, labels = 2007 + 0:7) + scale_y_continuous(breaks = 1:6, labels = paste("Route", 1:6), limits = c(.6, 6.7)) +
  labs(title = "Every pair of surveys is one comparison", subtitle = "Grey dots are route-by-year surveys (illustrative). Each pair gets D = 1 \u2212 \u03b6\u2082 / mean richness;\none regression then explains all pairs, using distance, time gap and the predictors.", x = NULL, y = NULL) + th + theme(panel.grid = element_blank())
save(sch, "s1_model_schematic", 8, 4.8)

# ---- Fig 2: the data (map + coverage) ----
cen <- fread(file.path(root9, "data/finland_route_centroids.csv")); rt <- data.table(site = p$sites, lat = xy[, 1], lon = xy[, 2], temp = tapply(p$env[, "temp_breed"], p$records$site, mean)[p$sites], n = as.vector(table(factor(p$records$site, p$sites))))
fin <- sf::st_crop(rnaturalearth::ne_countries(scale = 50, returnclass = "sf"), xmin = 19, xmax = 32, ymin = 59.5, ymax = 70.2)
mp <- ggplot() + geom_sf(data = fin, fill = "#f3f3f1", colour = "#bbbbbb", linewidth = .3) + geom_point(data = rt, aes(lon, lat, colour = temp, size = n), alpha = .85) +
  scale_colour_viridis_c(option = "C", direction = -1, name = "Breeding\ntemperature (°C)") + scale_size_area(max_size = 3, name = "Surveys\nper route") + coord_sf(xlim = c(19.5, 31.5), ylim = c(59.7, 70)) +
  labs(title = "566 survey routes", subtitle = "Colour: mean May–Jul temperature (FMI). Size: number of years surveyed.", x = NULL, y = NULL) + th + theme(legend.position = "right")
cov <- as.data.table(p$records)[, .(surveys = .N), by = .(year = time)]
cv <- ggplot(cov, aes(year, surveys)) + geom_col(fill = "#8aa0b8", width = .75) + labs(title = "Surveys per year", subtitle = "A rotating network: most routes miss most years", x = NULL, y = "Surveys") + th
save(mp + cv + plot_layout(widths = c(1.1, 1)), "s2_data", 10, 5.4)

# ---- Fig 3: fitted versus observed ----
lv <- melt(pr[, .(class, obs, `Distance and time only` = nuisance, `With environment` = full)], id.vars = c("class", "obs"), variable.name = "model", value.name = "fit")
lv[, class := factor(class, c("spatial", "temporal", "mixed"))]
sk <- lv[, .(r2 = r2(obs, fit)), .(class, model)]; sk[, txt := sprintf("R² = %.2f", r2)]
fv <- ggplot(lv, aes(fit, obs)) + geom_bin2d(bins = 28) + geom_abline(colour = ink, linetype = 2, linewidth = .4) + geom_text(data = sk, aes(x = .02, y = .97, label = txt), hjust = 0, size = 3, inherit.aes = FALSE, colour = ink) +
  facet_grid(model ~ class) + scale_fill_gradient(low = "#e4ebf6", high = "#1c3f80", name = "Pairs", trans = "sqrt") + coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title = "Fitted versus observed dissimilarity (q = 2)", subtitle = "Dashed line = perfect. Top: only geographic distance and time gap. Bottom: adding the five predictors.", x = "Fitted dissimilarity", y = "Observed dissimilarity") + th
save(fv, "s3_fitted_vs_observed", 8.4, 6)

# ---- Fig 4: how much each piece explains ----
fit <- wr
fm <- melt(fit, id.vars = c("q", "class"), measure.vars = c("r2_distance_time", "r2_with_environment")); fm[, `:=`(class = factor(class, c("spatial", "temporal", "mixed")), variable = factor(variable, c("r2_distance_time", "r2_with_environment"), c("Distance and time only", "With environment")), qq = paste("q =", q))]
r2p <- ggplot(fm, aes(class, value, fill = variable)) + geom_col(position = position_dodge(.75), width = .7) + geom_text(aes(label = sprintf("%.2f", value)), position = position_dodge(.75), vjust = -.4, size = 3, colour = ink) +
  facet_wrap(~qq) + scale_fill_manual(values = c("#b9c4d6", "#1c3f80"), name = NULL) + scale_y_continuous(limits = c(-.08, 1), expand = expansion(c(0, .05))) +
  labs(title = "Share of dissimilarity explained", subtitle = "In-sample R² against the mean. The environment mostly helps spatial and mixed comparisons.", x = NULL, y = "R²") + th
dr <- fread(file.path(root9, "results/simple_joint_drop_one.csv"))[q == 2 & class %in% c("spatial", "temporal", "mixed")]
dr[, `:=`(predictor = factor(lab[predictor], lab[order(-dr[class == "spatial"][match(names(lab), predictor), lost_r2_without])]), class = factor(class, c("spatial", "temporal", "mixed")))]
dp <- ggplot(dr, aes(predictor, lost_r2_without, fill = class)) + geom_col(position = position_dodge(.75), width = .7) + geom_hline(yintercept = 0, colour = ink, linewidth = .3) +
  scale_fill_manual(values = cl, name = NULL) + labs(title = "What is lost when one predictor is removed (q = 2)", subtitle = "Drop in R²; temperature dominates spatial comparisons, forest matters across time and space.", x = NULL, y = "Lost R²") + th + theme(axis.text.x = element_text(angle = 20, hjust = 1))
save(r2p / dp, "s4_what_explains", 8, 7)

# ---- Fig 5: turnover and nestedness along gradients (spatial pairs, same year) ----
zs <- st8_data(p, 2L, "spatial", "incidence", 2000L, seed = 1); sp <- data.table(turnover = zs$phi[, 1], nestedness = zs$phi[, 2])
sp[, km := hav(xy[p$records$site[zs$a[, 1]], ], xy[p$records$site[zs$a[, 2]], ])]
for (v in c("temp_breed", "forest", "built")) set(sp, j = v, value = abs(p$env[zs$a[, 1], v] - p$env[zs$a[, 2], v]))
write9(sp, "simple_spatial_pairs")
bn <- rbindlist(lapply(c("km", "temp_breed", "forest", "built"), function(v) { xv <- sp[[v]]; qv <- unique(quantile(xv, seq(0, 1, .1), na.rm = TRUE)); sp[, bin := cut(xv, qv, include.lowest = TRUE)]
  sp[!is.na(bin), .(x = mean(get(v)), Turnover = mean(turnover), Nestedness = mean(nestedness)), bin][, v := v] }))
bn <- melt(bn, id.vars = c("bin", "x", "v"), variable.name = "component", value.name = "value")
bn[, v := factor(v, c("km", "temp_breed", "forest", "built"), c("Geographic distance (km)", "Temperature difference (°C)", "Forest difference (fraction)", "Built-surface difference (log)"))]
tn <- ggplot(bn, aes(x, value, colour = component)) + geom_line(linewidth = .8) + geom_point(size = 1.8) + facet_wrap(~v, scales = "free_x") +
  scale_colour_manual(values = c(Turnover = "#2a6fdb", Nestedness = "#9b3fc0"), name = NULL) + scale_y_continuous(limits = c(0, NA)) +
  labs(title = "Spatial dissimilarity splits into turnover and nestedness", subtitle = "Mean over decile bins of route pairs in the same year (q = 2). Turnover drives the gradient; nestedness stays low.", x = NULL, y = "Mean component") + th
save(tn, "s5_turnover_nestedness", 8.4, 5.6)

# ---- Fig 6: fitted shape of the temperature and forest effects ----
cb <- rbindlist(lapply(c("temp_breed", "forest", "built"), function(v) { xv <- pr[class == "spatial", get(v)]; qv <- unique(quantile(xv, seq(0, 1, .1), na.rm = TRUE)); pr[class == "spatial", bin := cut(xv, qv, include.lowest = TRUE)]
  pr[class == "spatial" & !is.na(bin), .(x = mean(get(v)), Observed = mean(obs), `With environment` = mean(full), `Distance only` = mean(nuisance)), bin][, v := v] }))
cb <- melt(cb, id.vars = c("bin", "x", "v"), variable.name = "series", value.name = "value"); cb[, v := factor(v, c("temp_breed", "forest", "built"), c("Temperature difference (°C)", "Forest difference (fraction)", "Built-surface difference (log)"))]
rc <- ggplot(cb, aes(x, value, colour = series, linetype = series)) + geom_line(linewidth = .8) + geom_point(size = 1.5) + facet_wrap(~v, scales = "free_x") +
  scale_colour_manual(values = c(Observed = ink, `With environment` = "#2a6fdb", `Distance only` = "#a8a8a8"), name = NULL) + scale_linetype_manual(values = c(Observed = 1, `With environment` = 1, `Distance only` = 2), name = NULL) +
  labs(title = "Does the model reproduce the shape of the responses? (spatial pairs, q = 2)", subtitle = "Pairs binned by predictor difference. Distance alone misses the climate gradient; the environment terms follow it.", x = NULL, y = "Mean dissimilarity") + th
save(rc, "s6_response_shapes", 9, 4.2)

# ---- Fig 7: temporal change (loss and gain, and the four Tatsumi components) ----
lo <- fread(file.path(root9, "results/simple_local.csv")); tt <- fread(file.path(root9, "results/simple_tatsumi.csv"))
tt[, `:=`(lab = factor(component, c("loss_hom", "loss_dif", "gain_hom", "gain_dif"), c("Loss of shared\nspecies (homogenises)", "Loss of unshared\nspecies (differentiates)", "Gain of shared\nspecies (homogenises)", "Gain of unshared\nspecies (differentiates)")), dir = ifelse(mean < 0, "Lowers dissimilarity", "Raises dissimilarity"))]
tc <- ggplot(tt, aes(lab, mean, fill = dir)) + geom_col(width = .65) + geom_hline(yintercept = 0, colour = ink, linewidth = .3) + geom_text(aes(label = sprintf("%+.3f", mean), vjust = ifelse(mean < 0, 1.4, -.4)), size = 3.2, colour = ink) +
  scale_fill_manual(values = c("Lowers dissimilarity" = "#2a6fdb", "Raises dissimilarity" = "#c23b2a"), name = NULL) + scale_y_continuous(expand = expansion(.15)) +
  labs(title = "Year-to-year change between routes: four opposing forces", subtitle = sprintf("Mean effect of one year of change on route-pair dissimilarity.\nThe four nearly cancel: net = %+.4f.", tt$net_change_in_dissimilarity[1]), x = NULL, y = "Mean contribution") + th
lg <- data.table(k = factor(c("Loss", "Gain"), c("Loss", "Gain")), v = c(lo$loss, lo$gain))
lp <- ggplot(lg, aes(k, v)) + geom_col(fill = "#8aa0b8", width = .55) + geom_text(aes(label = sprintf("%.3f", v)), vjust = -.4, size = 3.2) + scale_y_continuous(limits = c(0, .16), expand = expansion(c(0, .05))) +
  labs(title = "Within a route, one year apart", subtitle = "Share of the community lost and gained (q = 2)", x = NULL, y = "Mean fraction") + th
save(lp + tc + plot_layout(widths = c(.7, 1.6)), "s7_change_components", 10, 4.8)

# ---- Tables (markdown) ----
ft <- function(x, dg = 3) formatC(x, format = "f", digits = dg)
sc <- fread(file.path(root9, "results/simple_spatial_correlations.csv")); sm <- fread(file.path(root9, "results/simple_spatial_means.csv"))
t1 <- data.table(Item = c("Routes", "Surveys (route-years)", "Years", "Species", "Predictors"), Value = c(length(p$sites), nrow(p$x), length(p$times), ncol(p$x), paste(lab[vars], collapse = ", ")))
t2 <- fit[, .(q, Comparison = class, `Mean dissimilarity` = ft(mean_dissimilarity), `R2 distance and time only` = ft(r2_distance_time, 2), `R2 with environment` = ft(r2_with_environment, 2))]
t3 <- dcast(fread(file.path(root9, "results/simple_joint_drop_one.csv"))[q == 2 & class %in% c("spatial", "temporal", "mixed")], predictor ~ class, value.var = "lost_r2_without")[order(-spatial)]
t3 <- t3[, .(Predictor = lab[predictor], Spatial = ft(spatial), Temporal = ft(temporal), Mixed = ft(mixed))]
t4 <- sc[, .(Variable = ifelse(predictor %in% names(lab), lab[predictor], predictor), `Turnover (rho)` = ft(rho_turnover, 2), `Nestedness (rho)` = ft(rho_nestedness, 2))]
t5 <- tt[, .(Component = gsub("\n", " ", lab), Mean = ft(mean, 4))]
md <- function(x) paste(c(paste0("| ", paste(names(x), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(x)), collapse = "|"), "|"), apply(x, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |"))), collapse = "\n")
writeLines(paste0("### Table 1. The data\n\n", md(t1), "\n\n### Table 2. Fit by comparison type (in-sample R2 within each type)\n\n", md(t2), "\n\n### Table 3. R2 lost when a predictor is removed (q = 2)\n\n", md(t3),
  "\n\n### Table 4. Spearman correlation with spatial turnover and nestedness (40,000 route pairs, q = 2)\n\n", md(t4), "\n\n### Table 5. Mean contribution of each Tatsumi component (one-year change, 9,426 contrasts)\n\n", md(t5), "\n"), file.path(root9, "results/simple_tables.md"))
cat("figures and tables done\n")
