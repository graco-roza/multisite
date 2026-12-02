# Central hypothesis: negligible directional biodiversity change does not necessarily indicate weak environmental influence. Existing fits only (no refitting, no new predictors);
# descriptive effect sizes with bootstrap intervals and permutation benchmarks for the mathematical structure (no formal significance tests).
# Per fit: observed directional change |N| (net change in dissimilarity), observed gross change A (|N| <= A by construction), gross environmental contribution G_env,
# absolute environmental compensation K_total = G_env - |net_env| (net_env = fitted net environmental contribution), proportional compensation K_total / G_env.
# Fits: every numerically stable fit (successful, finite, at most 0.1% extreme combinations; a pre-specified numerical criterion, not based on the quantities analysed), four-predictor models at
# orders 2, 3, 4 and human land-cover models at order 2; separately by dataset and dimension. Sensitivity: the cross-order matched set.
# Structural benchmarks (B permutations within each dataset x dimension x order x model):
#  * scale: G_env, |N| and K_total all grow with the overall amount of change A. Benchmark for raw associations: permute G_env / A among fits and multiply back by each fit's own A,
#    so G* keeps the scale link to A but has no other link to |N|.
#  * shared denominator: |N| / A and G_env / A share A. Benchmark for normalised associations: permute G_env among fits and divide by each fit's own A.
#  * compensation: K_total / G_env = 1 - |net_env| / G_env. If the model reproduces part of N, |net_env| shrinks with |N| and proportional compensation rises at small |N| for any G_env.
#    Benchmark: G* from the scale benchmark (at least |net_env|), with each fit's own net_env.
# Observed associations are interpreted only where they fall outside the benchmark range.
source("dev/syntheses/biotime_tream/00_common.R"); suppressMessages(library(ggplot2)); set.seed(20261203)
OUT <- file.path(RES, "central_hypothesis"); dir.create(OUT, showWarnings = FALSE); B <- 2000L; NB <- 2000L
read_set <- function(dir, model) rbindlist(lapply(list.files(file.path(PREP, dir), "\\.rds$", full.names = TRUE), function(f) { r <- readRDS(f); k <- r$key[, .(dataset, programme = as.character(programme), metric, q)]
  if (r$status != "ok") return(cbind(k, model = model, status = r$status)); c <- r$compensation
  cbind(k, model = model, status = "ok", extreme_share = r$diagnostics$extreme_share, A = c$observed_A, N = c$observed_N, G_env = c$G_env, K_total = c$K_total, net_env = c$net_env, prop_total = c$prop_total,
        K_within = c$K_within_predictors, K_between = c$K_between_predictors) }), fill = TRUE)
x <- rbind(read_set("models", "four predictors"), read_set("models_hlc", "human land cover"), fill = TRUE); x <- x[model == "four predictors" | q == 2L]
x[, stable := status == "ok" & is.finite(G_env) & is.finite(prop_total) & is.finite(A) & extreme_share <= 0.001]
x[, `:=`(absN = abs(N), G_over_A = G_env / A, K_over_A = K_total / A, absN_over_A = abs(N) / A, abs_net_env = abs(net_env))]
pl <- fread(file.path(RES, "cross_order", "programme_level_results.csv")); pl[, programme := as.character(programme)]
matched <- unique(pl[cross_order_set == TRUE & any_overflow == FALSE, .(dataset, programme, metric)])[, matched := TRUE]; x <- merge(x, matched, by = c("dataset", "programme", "metric"), all.x = TRUE); x[is.na(matched), matched := FALSE]
fwrite(x, file.path(OUT, "fits_with_quantities.csv")); cat("fits by group (stable / all):\n"); print(x[, .(all = .N, stable = sum(stable)), by = .(model, dataset, metric, q)])
sp <- function(a, b) suppressWarnings(cor(a, b, method = "spearman", use = "complete.obs"))
analyse <- function(d) {
  n <- nrow(d); r <- d$G_over_A; A <- d$A; aN <- d$absN; G <- d$G_env; K <- d$K_total; P <- d$prop_total; ne <- d$abs_net_env
  qs <- quantile(aN, c(.25, .75)); lo <- aN <= qs[1]; hi <- aN >= qs[2]
  obs <- c(rho_absN_G = sp(aN, G), rho_absN_K = sp(aN, K), rho_absN_prop = sp(aN, P), rho_absN_netenv = sp(aN, ne), rho_rel_absN_G = sp(aN / A, G / A), rho_rel_absN_K = sp(aN / A, K / A),
           ratio_G_low_high = median(G[lo]) / median(G[hi]), ratio_GA_low_high = median(r[lo]) / median(r[hi]), diff_prop_low_minus_high = median(P[lo]) - median(P[hi]),
           share_G_exceeds_absN_low = mean(G[lo] > aN[lo]), median_G_over_A_low = median(r[lo]), median_absN_over_A_low = median(aN[lo] / A[lo]), median_A_low = median(A[lo]), median_A_high = median(A[hi]))
  # structural benchmarks
  nul <- replicate(B, { rp <- sample(r); Gs <- rp * A; Gs2 <- pmax(Gs, ne); Gp <- sample(G)
    c(rho_absN_G = sp(aN, Gs), rho_absN_prop = sp(aN, 1 - ne / Gs2), rho_rel_absN_G = sp(aN / A, Gp / A), ratio_G_low_high = median(Gs[lo]) / median(Gs[hi]), diff_prop_low_minus_high = median((1 - ne / Gs2)[lo]) - median((1 - ne / Gs2)[hi])) })
  bench <- data.table(quantity = rownames(nul), benchmark_mean = rowMeans(nul), benchmark_lo = apply(nul, 1, quantile, .025), benchmark_hi = apply(nul, 1, quantile, .975))
  # bootstrap intervals of the observed quantities (resampling metacommunities)
  bt <- replicate(NB, { i <- sample.int(n, n, TRUE); a2 <- aN[i]; q2 <- quantile(a2, c(.25, .75)); l2 <- a2 <= q2[1]; h2 <- a2 >= q2[2]
    c(rho_absN_G = sp(a2, G[i]), rho_absN_K = sp(a2, K[i]), rho_absN_prop = sp(a2, P[i]), rho_absN_netenv = sp(a2, ne[i]), rho_rel_absN_G = sp(a2 / A[i], G[i] / A[i]), rho_rel_absN_K = sp(a2 / A[i], K[i] / A[i]),
      ratio_G_low_high = median(G[i][l2]) / median(G[i][h2]), ratio_GA_low_high = median(r[i][l2]) / median(r[i][h2]), diff_prop_low_minus_high = median(P[i][l2]) - median(P[i][h2]), share_G_exceeds_absN_low = mean(G[i][l2] > a2[l2])) })
  ci <- data.table(quantity = rownames(bt), ci_lo = apply(bt, 1, quantile, .025, na.rm = TRUE), ci_hi = apply(bt, 1, quantile, .975, na.rm = TRUE))
  out <- merge(merge(data.table(quantity = names(obs), observed = obs), ci, by = "quantity", all.x = TRUE), bench, by = "quantity", all.x = TRUE)
  out[, beyond_structure := fifelse(is.na(benchmark_lo), NA_character_, fifelse(observed > benchmark_hi, "above benchmark", fifelse(observed < benchmark_lo, "below benchmark", "within benchmark")))]
  out[, n := n]; out[, n_quartile := sum(lo)]; out }
res <- list()
for (set in c("all stable fits", "matched across orders")) { s <- x[stable == TRUE & (set == "all stable fits" | matched)]
  if (set == "matched across orders") s <- s[model == "four predictors"]
  for (g in split(s, by = c("model", "dataset", "metric", "q"), drop = TRUE)) { if (nrow(g) < 12) next; cat(set, g$model[1], g$dataset[1], g$metric[1], g$q[1], nrow(g), "\n")
    res[[length(res) + 1L]] <- cbind(set = set, model = g$model[1], dataset = g$dataset[1], metric = g$metric[1], q = g$q[1], analyse(g)) } }
R <- rbindlist(res); fwrite(R, file.path(OUT, "effect_sizes_and_benchmarks.csv"))
key <- c("rho_absN_G", "rho_rel_absN_G", "ratio_G_low_high", "ratio_GA_low_high", "share_G_exceeds_absN_low", "rho_absN_prop", "diff_prop_low_minus_high", "rho_absN_netenv")
print(R[set == "all stable fits" & quantity %in% key, .(model = substr(model, 1, 4), dataset, metric, q, n, quantity, obs = round(observed, 3), ci = sprintf("%.2f-%.2f", ci_lo, ci_hi), bench = sprintf("%.2f [%.2f-%.2f]", benchmark_mean, benchmark_lo, benchmark_hi), beyond_structure)], nrows = 300)
# quartile summaries (lowest versus highest quartile of |N|)
qt <- x[stable == TRUE][, quartile := { qq <- quantile(absN, c(.25, .75)); fifelse(absN <= qq[1], "lowest |N| quartile", fifelse(absN >= qq[2], "highest |N| quartile", "middle")) }, by = .(model, dataset, metric, q)]
qsum <- qt[quartile != "middle", .(n = .N, median_absN = median(absN), median_A = median(A), median_G = median(G_env), q25_G = quantile(G_env, .25), q75_G = quantile(G_env, .75), median_G_over_A = median(G_over_A), median_K = median(K_total), median_prop = median(prop_total), q25_prop = quantile(prop_total, .25), q75_prop = quantile(prop_total, .75), share_G_exceeds_absN = mean(G_env > absN)), by = .(model, dataset, metric, q, quartile)]
setorder(qsum, model, dataset, metric, q, quartile); fwrite(qsum, file.path(OUT, "quartile_summaries.csv"))
# ---- figure 1: G_env and proportional compensation along |N|, with binned medians and the scale benchmark
s <- x[stable == TRUE & model == "four predictors"]; s[, Dataset := toupper(dataset)]; s[, dim := factor(metric, c("incidence", "relative"), c("Incidence", "Relative abundance"))]; s[, Order := paste("Order", q)]
bins <- s[, { br <- unique(quantile(absN, seq(0, 1, 0.2))); b <- cut(absN, br, include.lowest = TRUE); .SD[, .(absN = median(absN), G = median(G_env), prop = median(prop_total), Gb = median(G_over_A * median(A))), by = .(b = b)] }, by = .(Dataset, dim, Order)]
pal <- c(BIOTIME = "#0072B2", TREAM = "#D55E00")
g1 <- ggplot(s, aes(absN, G_env, colour = Dataset)) + geom_abline(linetype = 2, colour = "grey55") + geom_point(alpha = 0.35, size = 1) + geom_line(data = bins, aes(absN, G), linewidth = 1) + geom_point(data = bins, aes(absN, G), size = 1.8) +
  scale_x_log10(labels = scales::label_number(drop0trailing = TRUE)) + scale_y_log10(labels = scales::label_number(drop0trailing = TRUE)) + scale_colour_manual(values = pal, name = NULL) + facet_grid(dim ~ Order) +
  labs(x = "Observed directional change |N| (log)", y = "Gross environmental contribution G_env (log)", title = "a  Gross environmental contributions along the gradient of directional change") +
  theme_classic(base_size = 10) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"), legend.position = "top", plot.title = element_text(face = "bold", size = 10))
g2 <- ggplot(s, aes(absN, prop_total, colour = Dataset)) + geom_point(alpha = 0.35, size = 1) + geom_line(data = bins, aes(absN, prop), linewidth = 1) + geom_point(data = bins, aes(absN, prop), size = 1.8) +
  scale_x_log10(labels = scales::label_number(drop0trailing = TRUE)) + scale_y_continuous(limits = c(0, 1)) + scale_colour_manual(values = pal, guide = "none") + facet_grid(dim ~ Order) +
  labs(x = "Observed directional change |N| (log)", y = "Proportional environmental compensation K_total / G_env", title = "b  Proportional environmental compensation along the same gradient") +
  theme_classic(base_size = 10) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold", size = 10))
ggsave(file.path(OUT, "figure_gradient_Genv_and_compensation.png"), gridExtra::arrangeGrob(g1, g2, ncol = 1, bottom = grid::textGrob("Points: numerically stable fits (one per metacommunity and order); lines: medians of |N| quintiles; dashed line in a: G_env = |N|. Four-predictor models; in sample, descriptive.", gp = grid::gpar(fontsize = 8), x = 0.02, hjust = 0)), width = 11, height = 10, dpi = 300, bg = "white")
# ---- figure 2: effect sizes with bootstrap intervals and the structural benchmark
e <- R[set == "all stable fits" & quantity %in% c("rho_absN_G", "rho_rel_absN_G", "ratio_G_low_high", "rho_absN_prop")]
for (v in c("observed", "ci_lo", "ci_hi", "benchmark_mean", "benchmark_lo", "benchmark_hi")) e[quantity == "ratio_G_low_high", (v) := log2(get(v))]
e[, panel := factor(quantity, c("rho_absN_G", "ratio_G_low_high", "rho_rel_absN_G", "rho_absN_prop"), c("Rank correlation |N| vs G_env", "log2 median G_env, lowest / highest |N| quartile", "Rank correlation |N|/A vs G_env/A", "Rank correlation |N| vs K_total/G_env"))]
e[, lab := sprintf("%s %s %s%s", toupper(dataset), ifelse(metric == "incidence", "inc", "rel"), ifelse(model == "four predictors", "", "HLC "), paste0("q", q))]; e[, lab := factor(lab, rev(sort(unique(lab))))]
g3 <- ggplot(e, aes(y = lab)) + geom_linerange(aes(xmin = benchmark_lo, xmax = benchmark_hi), colour = "grey75", linewidth = 4) + geom_point(aes(x = benchmark_mean), colour = "grey45", shape = 124, size = 3) +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi, colour = dataset), width = 0.25, orientation = "y") + geom_point(aes(x = observed, colour = dataset), size = 2) + scale_colour_manual(values = c(biotime = "#0072B2", tream = "#D55E00"), name = NULL) +
  facet_wrap(~ panel, scales = "free_x", nrow = 1) + labs(x = NULL, y = NULL, title = "Observed effect sizes (points, 95% bootstrap intervals) against the structural benchmark (grey band: 95% of permutations; tick: mean)",
    caption = "Benchmarks: raw quantities, G_env/A permuted and rescaled by each fit's A (scale only); normalised quantities, G_env permuted and divided by each fit's A (shared denominator); compensation, scale benchmark with each fit's own net_env. HLC = human land-cover models (order 2).") +
  theme_classic(base_size = 9) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"), legend.position = "top", plot.caption = element_text(hjust = 0), plot.title = element_text(size = 9))
ggsave(file.path(OUT, "figure_effect_sizes_vs_structure.png"), g3, width = 14, height = 6.5, dpi = 300, bg = "white")
