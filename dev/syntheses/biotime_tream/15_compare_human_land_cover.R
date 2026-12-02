# Four-predictor models (temperature, precipitation, agriculture, urban) versus three-predictor models (temperature, precipitation, human_land_cover = agriculture + urban), order 2,
# unpenalised, all other settings identical (same transitions, seeds, budget, nuisance terms). The original results are kept; no tests, no meta-analysis; in sample, descriptive.
# Matched fits: both models successful with finite contributions and no material overflow (at most 0.1% extreme combinations) in both.
# Compared: gross environmental contribution (G_env, and G_env / A), signed land-use contribution (E_N agriculture + E_N urban versus E_N human_land_cover), climate contribution
# (E_N temperature + E_N precipitation, and each), environmental compensation (K_within, K_between, K_total, and as shares of G_env), and explained deviance (D2 of the four parts, D2_env, R2 of A and N).
source("dev/syntheses/biotime_tream/00_common.R"); suppressMessages(library(ggplot2))
OUT <- file.path(RES, "human_land_cover"); dir.create(OUT, showWarnings = FALSE)
q25 <- function(v) as.numeric(quantile(v, .25, na.rm = TRUE)); q75 <- function(v) as.numeric(quantile(v, .75, na.rm = TRUE))
read_set <- function(dir, label) rbindlist(lapply(list.files(file.path(PREP, dir), "_q2\\.rds$", full.names = TRUE), function(f) { r <- readRDS(f); k <- r$key[, .(dataset, programme = as.character(programme), metric)]
  if (r$status != "ok") return(cbind(k, model = label, status = r$status))
  cn <- r$contributions; e <- function(v) { z <- cn$E_N[cn$predictor == v]; if (length(z)) z else 0 }; cmp <- r$compensation; dv <- r$deviance; R <- r$derived
  cbind(k, model = label, status = "ok", extreme_share = r$diagnostics$extreme_share, A = cmp$observed_A, N = cmp$observed_N, G_env = cmp$G_env, K_within = cmp$K_within_predictors, K_between = cmp$K_between_predictors, K_total = cmp$K_total,
        prop_within = cmp$prop_within, prop_between = cmp$prop_between, prop_total = cmp$prop_total, net_env = cmp$net_env,
        E_N_temperature = e("temperature_max"), E_N_precipitation = e("precipitation"), E_N_land_use = if (label == "four") e("agriculture_cover") + e("urban_cover") else e("human_land_cover"),
        E_N_agriculture = if (label == "four") e("agriculture_cover") else NA_real_, E_N_urban = if (label == "four") e("urban_cover") else NA_real_,
        D2_full_mean = mean(dv$D2_full), D2_env_mean = mean(dv$D2_env), dD2_env_mean = mean(dv$dD2_env), R2_A = R$R2_full[R$response == "A"], R2_N = R$R2_full[R$response == "N"], dR2_env_A = R$dR2_env[R$response == "A"], dR2_env_N = R$dR2_env[R$response == "N"]) }), fill = TRUE)
x <- rbind(read_set("models", "four"), read_set("models_hlc", "hlc"), fill = TRUE); x[, E_N_climate := E_N_temperature + E_N_precipitation]; x[, relG := G_env / A]
x[, stable := status == "ok" & is.finite(G_env) & is.finite(prop_total) & extreme_share <= 0.001]
fwrite(x, file.path(OUT, "fits_order2_four_and_three_predictors.csv"))
st <- x[, .(fits = .N, ok = sum(status == "ok"), stable = sum(stable, na.rm = TRUE)), by = .(dataset, metric, model)]; print(st)
mt <- dcast(x[stable == TRUE, .(dataset, programme, metric, model)], dataset + programme + metric ~ model, fun.aggregate = length)[four == 1 & hlc == 1, .(dataset, programme, metric)]
qs <- c("relG", "G_env", "E_N_land_use", "E_N_climate", "E_N_temperature", "E_N_precipitation", "K_within", "K_between", "K_total", "prop_within", "prop_between", "prop_total", "D2_full_mean", "D2_env_mean", "dD2_env_mean", "R2_A", "R2_N", "dR2_env_A", "dR2_env_N")
w <- dcast(merge(x, mt, by = c("dataset", "programme", "metric")), dataset + programme + metric + A + N ~ model, value.var = qs); fwrite(w, file.path(OUT, "matched_fits_wide.csv"))
cat("matched fits:\n"); print(w[, .N, by = .(dataset, metric)])
cmpt <- rbindlist(lapply(qs, function(v) { a <- w[[paste0(v, "_four")]]; b <- w[[paste0(v, "_hlc")]]; w[, .(quantity = v, n = .N, median_four = median(get(paste0(v, "_four")), na.rm = TRUE), q25_four = q25(get(paste0(v, "_four"))), q75_four = q75(get(paste0(v, "_four"))),
  median_three = median(get(paste0(v, "_hlc")), na.rm = TRUE), q25_three = q25(get(paste0(v, "_hlc"))), q75_three = q75(get(paste0(v, "_hlc"))), median_difference = median(get(paste0(v, "_hlc")) - get(paste0(v, "_four")), na.rm = TRUE),
  n_three_higher = sum(get(paste0(v, "_hlc")) > get(paste0(v, "_four")), na.rm = TRUE), n_three_lower = sum(get(paste0(v, "_hlc")) < get(paste0(v, "_four")), na.rm = TRUE),
  rank_correlation = suppressWarnings(cor(get(paste0(v, "_four")), get(paste0(v, "_hlc")), method = "spearman", use = "complete.obs")),
  same_sign = if (grepl("^E_N", v)) mean(sign(get(paste0(v, "_four"))) == sign(get(paste0(v, "_hlc"))), na.rm = TRUE) else NA_real_), by = .(dataset, metric)] }))
fwrite(cmpt, file.path(OUT, "comparison_four_vs_three_predictors.csv")); print(cmpt[, .(dataset, metric, quantity, n, four = signif(median_four, 3), three = signif(median_three, 3), diff = signif(median_difference, 2), up = n_three_higher, down = n_three_lower, r = round(rank_correlation, 2), same_sign = round(same_sign, 2))], nrows = 100)
# figure: three-predictor versus four-predictor value for the main quantities, one point per matched metacommunity
lab <- c(log_relG = "log10(G_env / A)", E_N_land_use = "Land-use net contribution\n(agri + urban vs human land cover)", E_N_climate = "Climate net contribution\n(temperature + precipitation)", prop_between = "Between-predictor\ncompensation (share of G_env)", prop_total = "Total compensation\n(share of G_env)", D2_full_mean = "Deviance explained\n(mean D2 of the four parts)")
w[, `:=`(log_relG_four = log10(relG_four), log_relG_hlc = log10(relG_hlc))]
d <- rbindlist(lapply(names(lab), function(v) w[, .(dataset, metric, programme, quantity = v, four = get(paste0(v, "_four")), three = get(paste0(v, "_hlc")))])); d[, quantity := factor(quantity, names(lab), lab)]
d[, grp := paste(toupper(dataset), ifelse(metric == "incidence", "incidence", "relative abundance"))]
g <- ggplot(d, aes(four, three, colour = grp)) + geom_abline(linetype = 2, colour = "grey50") + geom_point(alpha = 0.6, size = 1.4) + facet_wrap(~ quantity, scales = "free", nrow = 2) +
  scale_colour_manual(values = c("BIOTIME incidence" = "#0072B2", "BIOTIME relative abundance" = "#56B4E9", "TREAM incidence" = "#D55E00", "TREAM relative abundance" = "#E69F00"), name = NULL) +
  labs(x = "Four predictors (temperature, precipitation, agriculture, urban)", y = "Three predictors (temperature, precipitation, human land cover)", title = "Order 2: four-predictor versus three-predictor models, matched metacommunities",
       caption = "Dashed line: equal values. Matched fits successful in both models without material overflow. In sample, descriptive.") +
  theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"), legend.position = "bottom", plot.caption = element_text(hjust = 0))
ggsave(file.path(OUT, "four_vs_three_predictors_order2.png"), g, width = 12, height = 7.5, dpi = 200)
