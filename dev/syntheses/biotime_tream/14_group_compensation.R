# Between-predictor compensation by predictor group, from the existing unpenalised fits (no refitting, no tests; in sample, descriptive).
# For each fit, with E_N the net contribution of each driver (st_contributions), C = E_N(temperature) + E_N(precipitation) and L = E_N(agriculture) + E_N(urban):
#   K_climate   = |E_N temperature| + |E_N precipitation| - |C|        (cancellation between the two climate drivers)
#   K_land_use  = |E_N agriculture| + |E_N urban| - |L|                 (cancellation between the two land-use drivers)
#   K_climate_vs_land_use = |C| + |L| - |C + L|                         (cancellation between the summed climate and summed land-use contributions)
# These add up exactly to the total between-predictor compensation of the four drivers, K_between = sum |E_N| - |sum E_N|. A driver without usable change in a metacommunity contributes 0.
# Absolute amounts and amounts relative to the observed gross change A. Set: matched metacommunities (fits at orders 2, 3 and 4) without material overflow at any order.
source("dev/syntheses/biotime_tream/00_common.R"); suppressMessages(library(ggplot2))
OUT <- file.path(RES, "group_compensation"); dir.create(OUT, showWarnings = FALSE)
q25 <- function(v) as.numeric(quantile(v, .25, na.rm = TRUE)); q75 <- function(v) as.numeric(quantile(v, .75, na.rm = TRUE))
con <- fread(file.path(RES, "predictor_contributions", "predictor_contributions_by_fit.csv")); con[, programme := as.character(programme)]
w <- dcast(con, dataset + programme + metric + q + observed_A ~ predictor, value.var = "E_N", fill = 0)
for (v in c("temperature_max", "precipitation", "agriculture_cover", "urban_cover")) { if (!v %in% names(w)) w[, (v) := 0]; w[is.na(get(v)), (v) := 0] }
w[, `:=`(C = temperature_max + precipitation, L = agriculture_cover + urban_cover)]
w[, `:=`(K_climate = abs(temperature_max) + abs(precipitation) - abs(C), K_land_use = abs(agriculture_cover) + abs(urban_cover) - abs(L), K_climate_vs_land_use = abs(C) + abs(L) - abs(C + L),
         K_between_all = abs(temperature_max) + abs(precipitation) + abs(agriculture_cover) + abs(urban_cover) - abs(C + L), G_net = abs(temperature_max) + abs(precipitation) + abs(agriculture_cover) + abs(urban_cover))]
stopifnot(max(abs(w$K_between_all - (w$K_climate + w$K_land_use + w$K_climate_vs_land_use))) < 1e-12)
w[, `:=`(climate_land_use_opposing = C * L < 0, climate_pair_opposing = temperature_max * precipitation < 0, land_use_pair_opposing = agriculture_cover * urban_cover < 0)]
K <- c(K_climate = "Climate: temperature x precipitation", K_land_use = "Land use: agriculture x urban", K_climate_vs_land_use = "Climate versus land use (summed)", K_between_all = "All four drivers (total between-predictor)")
for (k in names(K)) w[, (paste0(k, "_over_A")) := get(k) / observed_A]
setorder(w, dataset, metric, programme, q); fwrite(w, file.path(OUT, "group_compensation_by_fit.csv"))
cat("fits:", nrow(w), "\n"); print(unique(w[, .(dataset, programme, metric)])[, .N, by = .(dataset, metric)])
sm <- rbindlist(lapply(names(K), function(k) w[, .(component = k, metacommunities = .N, median_K = median(get(k)), q25_K = q25(get(k)), q75_K = q75(get(k)),
  median_K_over_A = median(get(paste0(k, "_over_A"))), q25_K_over_A = q25(get(paste0(k, "_over_A"))), q75_K_over_A = q75(get(paste0(k, "_over_A"))),
  share_of_total_between = median(ifelse(K_between_all > 0, get(k) / K_between_all, NA), na.rm = TRUE), share_nonzero = mean(get(k) > 1e-15)), by = .(dataset, metric, q)]))
op <- w[, .(share_climate_pair_opposing = mean(climate_pair_opposing), share_land_use_pair_opposing = mean(land_use_pair_opposing), share_climate_vs_land_use_opposing = mean(climate_land_use_opposing)), by = .(dataset, metric, q)]
setorder(sm, dataset, metric, component, q); fwrite(sm, file.path(OUT, "group_compensation_summary_by_order.csv")); fwrite(op, file.path(OUT, "group_opposition_by_order.csv"))
wd <- dcast(w, dataset + programme + metric ~ q, value.var = paste0(names(K), "_over_A"))
pd <- rbindlist(lapply(names(K), function(k) rbindlist(lapply(list(c(3, 2), c(4, 2), c(4, 3)), function(p) { z <- copy(wd); z[, d := get(paste0(k, "_over_A_", p[1])) - get(paste0(k, "_over_A_", p[2]))]
  z[, .(component = k, contrast = paste0("q", p[1], " - q", p[2]), n = sum(is.finite(d)), median_difference = median(d, na.rm = TRUE), q25 = q25(d), q75 = q75(d), n_increase = sum(d > 0, na.rm = TRUE), n_decrease = sum(d < 0, na.rm = TRUE)), by = .(dataset, metric)] }))))
setorder(pd, dataset, metric, component, contrast); fwrite(pd, file.path(OUT, "group_compensation_paired_differences.csv"))
for (m in c("incidence", "relative")) {
  d <- melt(w[metric == m, c("dataset", "programme", "q", paste0(names(K), "_over_A")), with = FALSE], id.vars = c("dataset", "programme", "q"), variable.name = "component"); d[, component := factor(sub("_over_A$", "", component), names(K), K)]
  n <- d[, .(n = uniqueN(programme)), by = dataset]; d <- merge(d, n, by = "dataset"); d[, panel := sprintf("%s (n = %d)", toupper(dataset), n)]
  md <- d[, .(med = median(value), lo = q25(value), hi = q75(value)), by = .(panel, component, q)]
  g <- ggplot(d, aes(q, value, group = programme)) + geom_line(colour = "grey70", alpha = 0.45, linewidth = 0.3) + geom_point(colour = "grey60", alpha = 0.5, size = 0.6) +
    geom_errorbar(data = md, aes(x = q, ymin = lo, ymax = hi), inherit.aes = FALSE, width = 0.12, colour = "#0072B2", linewidth = 0.8) + geom_line(data = md, aes(q, med, group = 1), inherit.aes = FALSE, colour = "#0072B2", linewidth = 1.1) +
    geom_point(data = md, aes(q, med), inherit.aes = FALSE, colour = "#0072B2", size = 2.2) + scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 1e-3, base = 10), breaks = c(0, 0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1)) +
    facet_grid(panel ~ component, labeller = labeller(component = label_wrap_gen(22))) + scale_x_continuous(breaks = 2:4, name = "Zeta order (occupancy)") +
    labs(y = "Cancelled net contribution / observed gross change A (pseudo-log)", title = sprintf("Between-group compensation across orders, %s", if (m == "incidence") "incidence" else "relative abundance"),
      caption = "The first three components add up to the fourth exactly. Grey: one metacommunity (matched across orders, no material overflow). Blue: median and interquartile range. In sample, descriptive.") +
    theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"), plot.caption = element_text(hjust = 0))
  ggsave(file.path(OUT, sprintf("paired_cross_order_group_compensation_%s.png", m)), g, width = 13, height = 7, dpi = 200) }
print(sm[, .(dataset, metric, q, component, medK = signif(median_K, 2), medKA = signif(median_K_over_A, 2), iqr = sprintf("%.4f-%.4f", q25_K_over_A, q75_K_over_A), share_total = round(share_of_total_between, 2))], nrows = 60); print(op, digits = 2)
