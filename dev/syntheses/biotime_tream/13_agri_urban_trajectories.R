# Are opposing agricultural and urban contributions associated with opposing agricultural and urban trajectories? Order 2 only, existing unpenalised fits and harmonised predictors; no refitting, no tests.
# Trajectory correlation within a metacommunity: for every site, the change in agricultural cover and in urban cover between consecutive sampled years (percentage points); the Pearson and Spearman
# correlations of these paired changes over all sites and intervals of the metacommunity. A site-level alternative uses each site's linear trend (slope per year) of the two covers.
# Contribution opposition: the net contributions E_N of agriculture and urban cover (st_contributions) have opposite signs; K_pair = |E_N_agri| + |E_N_urban| - |E_N_agri + E_N_urban| (cancelled amount).
# Fits: order 2, successful, finite contributions, no material overflow (at most 0.1% extreme combinations), incidence and relative abundance separately.
source("dev/syntheses/biotime_tream/00_common.R"); suppressMessages(library(ggplot2))
OUT <- file.path(RES, "agri_urban_trajectories"); dir.create(OUT, showWarnings = FALSE)
traj <- rbindlist(lapply(c("tream", "biotime"), function(tag) {
  sy <- fread(file.path(PREP, paste0(tag, "_site_years_final.csv")))[, .(site = as.character(site), programme = as.character(programme), year, agriculture_cover, urban_cover)]; setorder(sy, programme, site, year)
  d <- sy[, .(d_agri = diff(agriculture_cover), d_urban = diff(urban_cover), dt = diff(year)), by = .(programme, site)]
  sl <- sy[, if (.N >= 2 && uniqueN(year) >= 2) .(slope_agri = unname(coef(lm(agriculture_cover ~ year))[2]), slope_urban = unname(coef(lm(urban_cover ~ year))[2])), by = .(programme, site)]
  cr <- function(a, b, m) if (length(a) >= 3 && sd(a) > 0 && sd(b) > 0) cor(a, b, method = m) else NA_real_
  a <- d[, .(intervals = .N, sites = uniqueN(site), share_intervals_agri_change = mean(abs(d_agri) > 1e-9), share_intervals_urban_change = mean(abs(d_urban) > 1e-9), mean_d_agri = mean(d_agri), mean_d_urban = mean(d_urban),
             cor_change_pearson = cr(d_agri, d_urban, "pearson"), cor_change_spearman = cr(d_agri, d_urban, "spearman"), share_intervals_opposite_change = mean(d_agri * d_urban < 0)), by = programme]
  b <- sl[, .(cor_trend_pearson = cr(slope_agri, slope_urban, "pearson"), share_sites_opposite_trend = mean(slope_agri * slope_urban < 0)), by = programme]
  cbind(dataset = tag, merge(a, b, by = "programme", all.x = TRUE)) }))
pl <- fread(file.path(RES, "cross_order", "programme_level_results.csv"))[q == 2L, .(dataset, programme = as.character(programme), metric, status, extreme_share, finite, A, N)]
con <- fread(file.path(RES, "models", "driver_contributions_by_fit.csv"))[q == 2L & predictor %in% c("agriculture_cover", "urban_cover")]; con[, programme := as.character(programme)]; con[, E_N := suppressWarnings(as.numeric(E_N))]
w <- dcast(con, dataset + programme + metric ~ predictor, value.var = "E_N"); setnames(w, c("agriculture_cover", "urban_cover"), c("E_N_agriculture", "E_N_urban"))
x <- merge(merge(pl, w, by = c("dataset", "programme", "metric")), traj, by = c("dataset", "programme"))
x[, used := status == "ok" & finite == TRUE & extreme_share <= 0.001 & is.finite(E_N_agriculture) & is.finite(E_N_urban)]
x[, `:=`(opposing_contributions = E_N_agriculture * E_N_urban < 0, K_pair = abs(E_N_agriculture) + abs(E_N_urban) - abs(E_N_agriculture + E_N_urban))]; x[, K_pair_over_A := K_pair / A]
x[, trajectory_sign := fifelse(is.na(cor_change_pearson), "no correlation (one cover does not change)", fifelse(cor_change_pearson < 0, "negative", "positive"))]
setorder(x, dataset, metric, programme); fwrite(x, file.path(OUT, "programme_level_agri_urban.csv"))
u <- x[used == TRUE]
sm <- u[, .(metacommunities = .N, share_opposing_contributions = mean(opposing_contributions), median_K_pair_over_A = median(K_pair_over_A), median_cor_change = median(cor_change_pearson, na.rm = TRUE)), by = .(dataset, metric, trajectory_sign)]
rel <- u[is.finite(cor_change_pearson), .(metacommunities = .N, spearman_cor_change_vs_K_pair_over_A = cor(cor_change_pearson, K_pair_over_A, method = "spearman"),
  share_opposing_when_cor_negative = mean(opposing_contributions[cor_change_pearson < 0]), share_opposing_when_cor_positive = mean(opposing_contributions[cor_change_pearson >= 0]),
  n_cor_negative = sum(cor_change_pearson < 0), n_cor_positive = sum(cor_change_pearson >= 0)), by = .(dataset, metric)]
setorder(sm, dataset, metric, trajectory_sign); fwrite(sm, file.path(OUT, "summary_by_trajectory_sign.csv")); fwrite(rel, file.path(OUT, "summary_association.csv"))
cat("fits used (order 2, no material overflow):\n"); print(u[, .N, by = .(dataset, metric)]); print(sm, digits = 3); print(rel, digits = 3)
u[, Dataset := toupper(dataset)]; u[, dim := factor(metric, c("incidence", "relative"), c("Incidence", "Relative abundance"))]; u[, Contributions := fifelse(opposing_contributions, "opposing", "same direction")]
lab <- rel[, .(Dataset = toupper(dataset), dim = factor(metric, c("incidence", "relative"), c("Incidence", "Relative abundance")),
  txt = sprintf("opposing: %.0f%% when r < 0 (n = %d), %.0f%% when r >= 0 (n = %d)", 100 * share_opposing_when_cor_negative, n_cor_negative, 100 * share_opposing_when_cor_positive, n_cor_positive))]
g <- ggplot(u[is.finite(cor_change_pearson)], aes(cor_change_pearson, K_pair_over_A, colour = Contributions)) + geom_vline(xintercept = 0, colour = "grey60") +
  geom_point(aes(size = sites), alpha = 0.7) + scale_size_area(max_size = 5, breaks = c(5, 50, 500), name = "Sites") + scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 1e-3, base = 10), breaks = c(0, 0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1, 3)) +
  scale_colour_manual(values = c(opposing = "#B2182B", `same direction` = "#4D4D4D"), name = "Agricultural and urban\nnet contributions") +
  geom_text(data = lab, aes(x = -1, y = Inf, label = txt), inherit.aes = FALSE, hjust = 0, vjust = 1.3, size = 2.7, colour = "grey25") + facet_grid(Dataset ~ dim) + coord_cartesian(xlim = c(-1, 1)) +
  labs(x = "Correlation between consecutive-year changes in agricultural and urban cover (within metacommunity)", y = "Cancelled net contribution K_pair / observed gross change A (pseudo-log)",
       title = "Opposing agricultural and urban contributions versus opposing land-cover trajectories (order 2)", caption = "One point per metacommunity (order-2 fits without material overflow; metacommunities where one cover never changes have no correlation and are not drawn). In sample, descriptive.") +
  theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"), legend.position = "right", plot.caption = element_text(hjust = 0))
ggsave(file.path(OUT, "scatter_trajectory_correlation_vs_opposition.png"), g, width = 12, height = 7.5, dpi = 200)
