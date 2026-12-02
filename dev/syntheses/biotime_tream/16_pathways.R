# Do the environmental drivers act through different pathways of regional compositional change? From the existing fits only (no refitting, no new predictors, no meta-analysis; in sample).
# The change in dissimilarity is split exactly into four pathways (st_transitions): loss-driven homogenisation (LH), loss-driven differentiation (LD), gain-driven homogenisation (GH) and
# gain-driven differentiation (GD). st_contributions() allocates the fitted change in the magnitude of each pathway exactly to the drivers: E_LH, E_LD, E_GH, E_GD for each driver.
# A positive value means the driver's observed environmental change increases that pathway (promotes it), a negative value that it decreases it (suppresses it).
# Per driver and metacommunity: signed contribution to each pathway, its magnitude relative to the observed gross change A, and its relative importance among the four pathways (|E_j| / sum |E|).
# Groups: climate = temperature + precipitation, land use = agriculture + urban (signed contributions summed per pathway).
# Compensation mechanism: when climate and land use push net change in opposite directions, do they act mainly through the same pathway with opposite signs, or through different pathways?
# Sets: original four-predictor models at orders 2, 3 and 4, matched metacommunities without material overflow (cross-order set); order-2 human_land_cover models as a sensitivity analysis.
source("dev/syntheses/biotime_tream/00_common.R"); suppressMessages(library(ggplot2))
OUT <- file.path(RES, "pathways"); dir.create(file.path(OUT, "figures"), recursive = TRUE, showWarnings = FALSE)
q25 <- function(v) as.numeric(quantile(v, .25, na.rm = TRUE)); q75 <- function(v) as.numeric(quantile(v, .75, na.rm = TRUE))
PW <- c(E_LH = "Loss-driven homogenisation", E_GH = "Gain-driven homogenisation", E_LD = "Loss-driven differentiation", E_GD = "Gain-driven differentiation")
PL <- c(temperature_max = "Temperature", precipitation = "Precipitation", agriculture_cover = "Agriculture", urban_cover = "Urban", human_land_cover = "Human land cover", climate = "Climate (T + P)", land_use = "Land use (A + U)")
read_contrib <- function(dir) rbindlist(lapply(list.files(file.path(PREP, dir), "\\.rds$", full.names = TRUE), function(f) { r <- readRDS(f); if (r$status != "ok") return(NULL)
  cbind(r$key[, .(dataset, programme = as.character(programme), metric, q)], r$contributions[, .(predictor, E_LH, E_LD, E_GH, E_GD, E_N)], observed_A = r$compensation$observed_A, extreme_share = r$diagnostics$extreme_share) }))
add_groups <- function(d, groups) { g <- rbindlist(lapply(names(groups), function(k) d[predictor %in% groups[[k]], .(predictor = k, E_LH = sum(E_LH), E_LD = sum(E_LD), E_GH = sum(E_GH), E_GD = sum(E_GD), E_N = sum(E_N), observed_A = observed_A[1], extreme_share = extreme_share[1]), by = .(dataset, programme, metric, q)])); rbind(d, g) }
long_pathways <- function(d) { x <- melt(d, id.vars = c("dataset", "programme", "metric", "q", "predictor", "observed_A", "extreme_share", "E_N"), measure.vars = names(PW), variable.name = "pathway", value.name = "E")
  x[, `:=`(rel_E = E / observed_A, abs_rel_E = abs(E) / observed_A)]; x[, importance := abs(E) / sum(abs(E)), by = .(dataset, programme, metric, q, predictor)]; x[!is.finite(importance), importance := NA_real_]
  x[, effect := fifelse(E > 0, "promotes", fifelse(E < 0, "suppresses", "no effect"))]; x }
# ---- original four-predictor models, matched stable metacommunities at orders 2-4
pl <- fread(file.path(RES, "cross_order", "programme_level_results.csv")); pl[, programme := as.character(programme)]
matched <- unique(pl[cross_order_set == TRUE & any_overflow == FALSE, .(dataset, programme, metric)])
c4 <- merge(read_contrib("models"), matched, by = c("dataset", "programme", "metric")); c4 <- c4[q %in% 2:4]
for (v in c("E_LH", "E_LD", "E_GH", "E_GD", "E_N")) c4[, (v) := as.numeric(get(v))]; c4 <- c4[is.finite(E_LH + E_LD + E_GH + E_GD)]
c4 <- add_groups(c4, list(climate = c("temperature_max", "precipitation"), land_use = c("agriculture_cover", "urban_cover")))
L4 <- long_pathways(c4); L4[, predictor_label := factor(PL[predictor], PL)]; L4[, pathway_label := factor(PW[as.character(pathway)], PW)]
fwrite(L4, file.path(OUT, "pathway_contributions_by_metacommunity.csv")); cat("matched metacommunities:\n"); print(unique(L4[, .(dataset, programme, metric)])[, .N, by = .(dataset, metric)])
S4 <- L4[, .(metacommunities = .N, median_E = median(E), q25_E = q25(E), q75_E = q75(E), median_rel_E = median(rel_E), median_abs_rel_E = median(abs_rel_E), q25_abs_rel_E = q25(abs_rel_E), q75_abs_rel_E = q75(abs_rel_E),
  median_importance = median(importance, na.rm = TRUE), q25_importance = q25(importance), q75_importance = q75(importance), share_promotes = mean(effect == "promotes"), share_suppresses = mean(effect == "suppresses"), share_no_effect = mean(effect == "no effect")),
  by = .(dataset, metric, q, predictor, pathway)]
setorder(S4, dataset, metric, q, predictor, pathway); fwrite(S4, file.path(OUT, "pathway_summary_by_predictor.csv"))
# ---- specialisation: profiles, dominant pathway, homogenisation vs differentiation and loss vs gain orientation
prof <- dcast(L4, dataset + programme + metric + q + predictor + E_N + observed_A ~ pathway, value.var = "E")
prof[, tot := abs(E_LH) + abs(E_LD) + abs(E_GH) + abs(E_GD)]
prof[, `:=`(share_homogenising_pathways = (abs(E_LH) + abs(E_GH)) / tot, share_loss_pathways = (abs(E_LH) + abs(E_LD)) / tot,
            dominant_pathway = c("E_LH", "E_LD", "E_GH", "E_GD")[max.col(cbind(abs(E_LH), abs(E_LD), abs(E_GH), abs(E_GD)), ties.method = "first")])]
prof[tot == 0, c("share_homogenising_pathways", "share_loss_pathways", "dominant_pathway") := list(NA_real_, NA_real_, NA_character_)]
fwrite(prof, file.path(OUT, "pathway_profiles_by_metacommunity.csv"))
dom <- prof[!is.na(dominant_pathway), .N, by = .(dataset, metric, q, predictor, dominant_pathway)][, share := N / sum(N), by = .(dataset, metric, q, predictor)]; fwrite(dom, file.path(OUT, "dominant_pathway_shares.csv"))
spec <- prof[, .(metacommunities = sum(is.finite(share_loss_pathways)), median_share_homogenising_pathways = median(share_homogenising_pathways, na.rm = TRUE), q25_h = q25(share_homogenising_pathways), q75_h = q75(share_homogenising_pathways),
  median_share_loss_pathways = median(share_loss_pathways, na.rm = TRUE), q25_loss = q25(share_loss_pathways), q75_loss = q75(share_loss_pathways)), by = .(dataset, metric, q, predictor)]
fwrite(spec, file.path(OUT, "pathway_specialisation_summary.csv"))
# ---- compensation mechanism: climate versus land use
cl <- merge(prof[predictor == "climate", .(dataset, programme, metric, q, cN = E_N, cLH = E_LH, cLD = E_LD, cGH = E_GH, cGD = E_GD, c_dom = dominant_pathway)],
            prof[predictor == "land_use", .(dataset, programme, metric, q, lN = E_N, lLH = E_LH, lLD = E_LD, lGH = E_GH, lGD = E_GD, l_dom = dominant_pathway)], by = c("dataset", "programme", "metric", "q"))
cl[, cosine := (cLH * lLH + cLD * lLD + cGH * lGH + cGD * lGD) / sqrt((cLH^2 + cLD^2 + cGH^2 + cGD^2) * (lLH^2 + lLD^2 + lGH^2 + lGD^2))]
cl[, `:=`(net_opposing = cN * lN < 0, same_dominant_pathway = c_dom == l_dom)]
cl[, mechanism := fifelse(!net_opposing | is.na(c_dom) | is.na(l_dom), NA_character_, fifelse(same_dominant_pathway, "same dominant pathway, opposite direction", "different dominant pathways"))]
cl[, per_pathway_opposition := (sign(cLH) * sign(lLH) < 0) + (sign(cLD) * sign(lLD) < 0) + (sign(cGH) * sign(lGH) < 0) + (sign(cGD) * sign(lGD) < 0)]
fwrite(cl, file.path(OUT, "climate_vs_land_use_by_metacommunity.csv"))
mech <- cl[, .(metacommunities = .N, share_net_opposing = mean(net_opposing, na.rm = TRUE), n_net_opposing = sum(net_opposing, na.rm = TRUE),
  share_different_dominant_when_opposing = mean(mechanism == "different dominant pathways", na.rm = TRUE), share_different_dominant_when_not_opposing = mean(!same_dominant_pathway[!net_opposing], na.rm = TRUE),
  median_cosine_when_opposing = median(cosine[net_opposing], na.rm = TRUE), median_cosine_when_not_opposing = median(cosine[!net_opposing], na.rm = TRUE),
  median_pathways_with_opposite_sign = as.numeric(median(per_pathway_opposition))), by = .(dataset, metric, q)]
setorder(mech, dataset, metric, q); fwrite(mech, file.path(OUT, "compensation_mechanism_summary.csv")); print(mech, digits = 2)
# ---- figures
cols <- c(promotes = "#B2182B", suppresses = "#2166AC")
for (ds in c("biotime", "tream")) for (m in c("incidence", "relative")) {
  d <- S4[dataset == ds & metric == m & predictor %in% c("temperature_max", "precipitation", "agriculture_cover", "urban_cover", "climate", "land_use")]; d[, predictor_label := factor(PL[predictor], rev(PL))]; d[, pathway_label := factor(PW[as.character(pathway)], PW)]
  db <- rbind(d[, .(predictor_label, pathway_label, q, effect = "promotes", value = 100 * share_promotes)], d[, .(predictor_label, pathway_label, q, effect = "suppresses", value = -100 * share_suppresses)])
  n <- unique(L4[dataset == ds & metric == m, programme]);
  g <- ggplot(db, aes(value, predictor_label, fill = effect)) + geom_col(width = 0.7) + geom_vline(xintercept = 0, colour = "grey30") + geom_vline(xintercept = c(-50, 50), colour = "grey80", linetype = 3) +
    scale_fill_manual(values = cols, name = NULL) + scale_x_continuous(limits = c(-100, 100), breaks = c(-100, -50, 0, 50, 100), labels = c("100", "50", "0", "50", "100")) + facet_grid(paste("Order", q) ~ pathway_label, labeller = labeller(pathway_label = label_wrap_gen(16))) +
    labs(x = "% of metacommunities in which the driver suppresses (left) or promotes (right) the pathway", y = NULL, title = sprintf("%s, %s: drivers promoting or suppressing each pathway (n = %d matched metacommunities)", toupper(ds), if (m == "incidence") "incidence" else "relative abundance", length(n)),
         caption = "Fitted contributions of observed environmental change to each pathway (st_contributions). Climate = temperature + precipitation, land use = agriculture + urban. In sample, descriptive.") +
    theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"), legend.position = "bottom", plot.caption = element_text(hjust = 0))
  ggsave(file.path(OUT, "figures", sprintf("diverging_%s_%s.png", ds, m)), g, width = 13, height = 7.5, dpi = 200) }
for (m in c("incidence", "relative")) {
  d <- S4[metric == m & predictor %in% c("temperature_max", "precipitation", "agriculture_cover", "urban_cover")]; d[, predictor_label := factor(PL[predictor], rev(PL[1:4]))]; d[, pathway_label := factor(PW[as.character(pathway)], PW)]
  d[, lab := sprintf("%.0f%%\n%.4f", 100 * median_importance, median_abs_rel_E)]; d[, panel := sprintf("%s, order %d", toupper(dataset), q)]
  g <- ggplot(d, aes(pathway_label, predictor_label, fill = median_importance)) + geom_tile(colour = "white", linewidth = 0.8) + geom_text(aes(label = lab), size = 2.5, lineheight = 0.9) +
    scale_fill_gradient(low = "#F7F7F7", high = "#4D9221", limits = c(0, NA), name = "Median relative\nimportance\n(|E_j| / sum |E|)") + facet_wrap(~ panel, nrow = 2) + scale_x_discrete(labels = function(x) gsub(" ", "\n", x)) +
    labs(x = NULL, y = NULL, title = sprintf("Driver-by-pathway contributions, %s", if (m == "incidence") "incidence" else "relative abundance"), caption = "Cell: median relative importance of the pathway for the driver (top) and median |contribution| / observed gross change A (bottom). Matched metacommunities without material overflow.") +
    theme_minimal(base_size = 9) + theme(panel.grid = element_blank(), strip.text = element_text(face = "bold"), plot.caption = element_text(hjust = 0))
  ggsave(file.path(OUT, "figures", sprintf("heatmap_driver_by_pathway_%s.png", m)), g, width = 13, height = 7, dpi = 200)
  p <- prof[metric == m & predictor %in% c("climate", "land_use")]; p <- melt(p, id.vars = c("dataset", "programme", "q", "predictor"), measure.vars = c("share_homogenising_pathways", "share_loss_pathways"), variable.name = "index")
  p[, index := factor(index, c("share_homogenising_pathways", "share_loss_pathways"), c("Share through homogenising pathways (LH + GH)", "Share through loss pathways (LH + LD)"))]; p[, grp := paste(toupper(dataset), PL[predictor])]
  md <- p[, .(med = median(value, na.rm = TRUE), lo = q25(value), hi = q75(value)), by = .(grp, index, q)]
  g2 <- ggplot(p, aes(q, value, group = programme)) + geom_hline(yintercept = 0.5, colour = "grey75", linetype = 3) + geom_line(colour = "grey70", alpha = 0.4, linewidth = 0.3) +
    geom_errorbar(data = md, aes(x = q, ymin = lo, ymax = hi), inherit.aes = FALSE, width = 0.12, colour = "#0072B2", linewidth = 0.8) + geom_line(data = md, aes(q, med, group = 1), inherit.aes = FALSE, colour = "#0072B2", linewidth = 1.1) +
    geom_point(data = md, aes(q, med), inherit.aes = FALSE, colour = "#0072B2", size = 2) + facet_grid(index ~ grp, labeller = labeller(index = label_wrap_gen(28))) + scale_x_continuous(breaks = 2:4, name = "Zeta order (occupancy)") + scale_y_continuous(limits = c(0, 1)) +
    labs(y = "Share of the driver group's absolute pathway contributions", title = sprintf("Pathway specialisation of climate and land use across orders, %s", if (m == "incidence") "incidence" else "relative abundance"), caption = "Grey: one matched metacommunity. Blue: median and IQR. 0.5 = no specialisation.") +
    theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"), plot.caption = element_text(hjust = 0))
  ggsave(file.path(OUT, "figures", sprintf("paired_cross_order_specialisation_%s.png", m)), g2, width = 13, height = 6.5, dpi = 200) }
# ---- sensitivity: order 2, human land cover models (matched with the four-predictor models)
hm <- fread(file.path(RES, "human_land_cover", "matched_fits_wide.csv"))[, .(dataset, programme = as.character(programme), metric)]
ch <- merge(read_contrib("models_hlc")[q == 2L], hm, by = c("dataset", "programme", "metric")); for (v in c("E_LH", "E_LD", "E_GH", "E_GD", "E_N")) ch[, (v) := as.numeric(get(v))]
ch <- add_groups(ch, list(climate = c("temperature_max", "precipitation"))); Lh <- long_pathways(ch[is.finite(E_LH + E_LD + E_GH + E_GD)])
c2 <- merge(read_contrib("models")[q == 2L], hm, by = c("dataset", "programme", "metric")); for (v in c("E_LH", "E_LD", "E_GH", "E_GD", "E_N")) c2[, (v) := as.numeric(get(v))]
c2 <- add_groups(c2, list(climate = c("temperature_max", "precipitation"), land_use = c("agriculture_cover", "urban_cover"))); L2 <- long_pathways(c2[is.finite(E_LH + E_LD + E_GH + E_GD)])
sens <- rbind(L2[predictor %in% c("land_use", "climate"), .(model = "four predictors", predictor = PL[predictor], dataset, metric, pathway, programme, E, abs_rel_E, importance)],
              Lh[predictor %in% c("human_land_cover", "climate"), .(model = "human land cover", predictor = fifelse(predictor == "human_land_cover", "Land use (A + U)", PL[predictor]), dataset, metric, pathway, programme, E, abs_rel_E, importance)])
ss <- sens[, .(metacommunities = .N, share_promotes = mean(E > 0), share_suppresses = mean(E < 0), median_abs_rel_E = median(abs_rel_E), median_importance = median(importance, na.rm = TRUE)), by = .(model, dataset, metric, predictor, pathway)]
setorder(ss, dataset, metric, predictor, pathway, model); fwrite(ss, file.path(OUT, "sensitivity_order2_human_land_cover.csv"))
ag <- dcast(sens, dataset + metric + predictor + pathway + programme ~ model, value.var = "E")[, .(sign_agreement = mean(sign(`four predictors`) == sign(`human land cover`), na.rm = TRUE), rank_correlation = suppressWarnings(cor(`four predictors`, `human land cover`, method = "spearman", use = "complete.obs"))), by = .(dataset, metric, predictor, pathway)]
fwrite(ag, file.path(OUT, "sensitivity_order2_agreement.csv")); print(ag, digits = 2)
print(spec[predictor %in% c("climate", "land_use")], digits = 2)
