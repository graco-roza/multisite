# Signed contributions of temperature, precipitation, agricultural cover and urban cover to regional compositional change, from the existing unpenalised fits (07_models.R with
# MODEL_LAMBDA = 0, extreme combinations left out by st_contributions). No refitting, no meta-analysis. Descriptive, in sample.
# Set: metacommunities matched across orders 2, 3 and 4 (successful fits at all three) and without material overflow (<= 0.1% extreme combinations) at any order, separately for incidence and relative abundance.
# Signs: E_H = contribution to gross homogenisation, E_F = to gross differentiation, E_N = E_F - E_H = to net change (positive: differentiating, negative: homogenising).
# Pairs: two predictors oppose when their net contributions have opposite signs; K_pair = |E_N1| + |E_N2| - |E_N1 + E_N2| is the amount of net contribution they cancel.
source("dev/syntheses/biotime_tream/00_common.R"); suppressMessages({library(ggplot2)})
IN <- file.path(RES, "models"); CO <- file.path(RES, "cross_order"); OUT <- file.path(RES, "predictor_contributions"); dir.create(file.path(OUT, "figures"), recursive = TRUE, showWarnings = FALSE)
PL <- c(temperature_max = "Temperature", precipitation = "Precipitation", agriculture_cover = "Agriculture", urban_cover = "Urban"); COL <- c(Temperature = "#D55E00", Precipitation = "#0072B2", Agriculture = "#E69F00", Urban = "#666666")
q25 <- function(v) as.numeric(quantile(v, .25, na.rm = TRUE)); q75 <- function(v) as.numeric(quantile(v, .75, na.rm = TRUE))
pl <- fread(file.path(CO, "programme_level_results.csv")); pl[, programme := as.character(programme)]
matched <- unique(pl[cross_order_set == TRUE & any_overflow == FALSE, .(dataset, programme, metric)])
con <- fread(file.path(IN, "driver_contributions_by_fit.csv")); con[, programme := as.character(programme)]
for (v in c("E_H", "E_F", "E_N", "E_A", "observed_A", "observed_N")) con[, (v) := suppressWarnings(as.numeric(get(v)))]
con <- merge(con, matched, by = c("dataset", "programme", "metric")); con[, predictor_label := factor(PL[predictor], PL)]
con[, `:=`(rel_E_N = E_N / observed_A, rel_E_H = E_H / observed_A, rel_E_F = E_F / observed_A)]
cat("matched metacommunities:\n"); print(matched[, .N, by = .(dataset, metric)]); cat("rows with undefined contributions:", sum(!is.finite(con$E_N)), "\n")
fwrite(con[, .(dataset, programme, metric, q, predictor, E_H, E_F, E_N, E_A, observed_A, observed_N, rel_E_H, rel_E_F, rel_E_N)], file.path(OUT, "predictor_contributions_by_fit.csv"))
# --- signed contributions by dataset, dimension, order and predictor
sm <- con[is.finite(E_N), .(metacommunities = .N, median_E_N = median(E_N), q25_E_N = q25(E_N), q75_E_N = q75(E_N), median_rel_E_N = median(rel_E_N), q25_rel_E_N = q25(rel_E_N), q75_rel_E_N = q75(rel_E_N),
  share_differentiating = mean(E_N > 0), share_homogenising = mean(E_N < 0), median_abs_rel_E_N = median(abs(rel_E_N)), median_E_H = median(E_H), median_E_F = median(E_F), median_rel_E_H = median(rel_E_H), median_rel_E_F = median(rel_E_F)),
  by = .(dataset, metric, q, predictor)]
setorder(sm, dataset, metric, q, -median_abs_rel_E_N); fwrite(sm, file.path(OUT, "predictor_contributions_summary.csv"))
# --- pairwise opposition
w <- dcast(con, dataset + programme + metric + q ~ predictor, value.var = "E_N"); A <- unique(con[, .(dataset, programme, metric, q, observed_A)]); w <- merge(w, A, by = c("dataset", "programme", "metric", "q"))
prs <- t(combn(names(PL), 2))
op <- rbindlist(lapply(seq_len(nrow(prs)), function(i) { a <- prs[i, 1]; b <- prs[i, 2]; x <- w[is.finite(get(a)) & is.finite(get(b))]
  x[, `:=`(ea = get(a), eb = get(b))]; x[, `:=`(opposing = ea * eb < 0, K_pair = abs(ea) + abs(eb) - abs(ea + eb))]
  x[, .(predictor_1 = a, predictor_2 = b, metacommunities = .N, share_opposing = mean(opposing), n_opposing = sum(opposing),
        median_K_pair_when_opposing = median(K_pair[opposing]), median_rel_K_pair_when_opposing = median((K_pair / observed_A)[opposing]),
        median_abs_E_N_1_when_opposing = median(abs(ea[opposing])), median_abs_E_N_2_when_opposing = median(abs(eb[opposing])),
        share_1_differentiating_when_opposing = mean(ea[opposing] > 0)), by = .(dataset, metric, q)] }))
op[, pair := paste(PL[predictor_1], "x", PL[predictor_2])]; setorder(op, dataset, metric, q, -share_opposing); op[, rank_within := seq_len(.N), by = .(dataset, metric, q)]
fwrite(op, file.path(OUT, "opposition_pairs.csv"))
top <- op[, .SD[1], by = .(dataset, metric, q)]; fwrite(top, file.path(OUT, "most_frequently_opposing_pair.csv")); print(top[, .(dataset, metric, q, pair, metacommunities, share_opposing, median_rel_K_pair_when_opposing)], digits = 3)
overall <- op[, .(mean_share_opposing = mean(share_opposing), times_ranked_first = sum(rank_within == 1L), median_rel_K = median(median_rel_K_pair_when_opposing, na.rm = TRUE)), by = .(dataset, metric, pair)][order(dataset, metric, -mean_share_opposing)]
fwrite(overall, file.path(OUT, "opposition_pairs_across_orders.csv")); print(overall, digits = 3)
# --- figure: signed net contribution relative to observed gross change, per predictor, dataset and order
for (m in c("incidence", "relative")) {
  d <- con[metric == m & is.finite(rel_E_N)]; n <- d[, .(n = uniqueN(programme)), by = dataset]; d <- merge(d, n, by = "dataset"); d[, panel := sprintf("%s (n = %d)", toupper(dataset), n)]
  s2 <- sm[metric == m]; s2 <- merge(s2, n, by = "dataset"); s2[, panel := sprintf("%s (n = %d)", toupper(dataset), n)]; s2[, predictor_label := factor(PL[predictor], PL)]
  s2[, lab := sprintf("%.0f%% / %.0f%%", 100 * share_differentiating, 100 * share_homogenising)]
  g <- ggplot(d, aes(predictor_label, rel_E_N, colour = predictor_label)) + geom_hline(yintercept = 0, colour = "grey55") +
    geom_jitter(width = 0.18, height = 0, alpha = 0.35, size = 0.9) + geom_boxplot(outlier.shape = NA, fill = NA, width = 0.5, colour = "grey15", linewidth = 0.4) +
    geom_text(data = s2, aes(predictor_label, y = Inf, label = lab), inherit.aes = FALSE, vjust = 1.3, size = 2.5, colour = "grey25") +
    scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 0.005, base = 10), breaks = c(-1, -0.3, -0.1, -0.03, -0.01, 0, 0.01, 0.03, 0.1, 0.3, 1)) + scale_colour_manual(values = COL, guide = "none") +
    facet_grid(panel ~ paste("Order", q)) + labs(x = NULL, y = "Net contribution E_N / observed gross change A (pseudo-log)", title = sprintf("Signed contributions of the four drivers to net compositional change, %s", if (m == "incidence") "incidence" else "relative abundance"),
      caption = "Positive: the driver pushes towards differentiation; negative: towards homogenisation. Top: % of metacommunities differentiating / homogenising. Matched metacommunities, no material overflow. In sample, descriptive.") +
    theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"), plot.caption = element_text(hjust = 0))
  ggsave(file.path(OUT, "figures", sprintf("predictor_contributions_%s.png", m)), g, width = 12, height = 7, dpi = 200)
  # opposition matrix: share of metacommunities where the two drivers push net change in opposite directions; label: share and median cancelled amount / A
  o <- op[metric == m]; o2 <- rbind(o[, .(dataset, q, p1 = predictor_1, p2 = predictor_2, share_opposing, rel = median_rel_K_pair_when_opposing)], o[, .(dataset, q, p1 = predictor_2, p2 = predictor_1, share_opposing, rel = median_rel_K_pair_when_opposing)])
  o2[, `:=`(p1 = factor(PL[p1], PL), p2 = factor(PL[p2], rev(PL)))]; o2[, lab := sprintf("%.0f%%\n%.3f", 100 * share_opposing, rel)]; o2 <- merge(o2, n, by = "dataset"); o2[, panel := sprintf("%s (n = %d)", toupper(dataset), n)]
  g2 <- ggplot(o2, aes(p1, p2, fill = share_opposing)) + geom_tile(colour = "white", linewidth = 0.8) + geom_text(aes(label = lab), size = 2.6, lineheight = 0.9) +
    scale_fill_gradient(low = "#F2F2F2", high = "#B2182B", limits = c(0, 1), name = "Share of\nmetacommunities\nwith opposing\nnet contributions") + facet_grid(panel ~ paste("Order", q)) + coord_equal() +
    labs(x = NULL, y = NULL, title = sprintf("How often driver pairs push net change in opposite directions, %s", if (m == "incidence") "incidence" else "relative abundance"),
      caption = "Cell: share opposing (top) and median cancelled net contribution K_pair / observed gross change A when they oppose (bottom). Matched metacommunities, no material overflow.") +
    theme_minimal(base_size = 10) + theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 30, hjust = 1), strip.text = element_text(face = "bold"), plot.caption = element_text(hjust = 0))
  ggsave(file.path(OUT, "figures", sprintf("opposition_matrix_%s.png", m)), g2, width = 11, height = 7.5, dpi = 200) }
print(sm[, .(dataset, metric, q, predictor, n = metacommunities, med = signif(median_rel_E_N, 2), iqr = sprintf("%.3f to %.3f", q25_rel_E_N, q75_rel_E_N), diff = round(share_differentiating, 2), homog = round(share_homogenising, 2))], nrows = 60)
