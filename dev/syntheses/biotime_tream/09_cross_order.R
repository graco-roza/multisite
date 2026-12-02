# Cross-order comparison of the fitted change models (07_models.R), without refitting and without filtering on R2. Descriptive only.
# Set: for each dataset and biodiversity dimension (incidence, relative abundance), the metacommunities whose fits at orders 2, 3 and 4 all succeeded and have finite contributions.
# Quantities per fit:  gross environmental contribution relative to observed gross change (G_env / A); compensation within predictors, between predictors and in total (shares of G_env);
# absolute observed net change |N| against G_env (is G_env larger than |N|, i.e. do weak net changes hide substantial fitted environmental contributions?).
# Model diagnostics (overflow share, identity errors, R2, deviance explained, number of combinations) are kept for later sensitivity analyses.
source("dev/syntheses/biotime_tream/00_common.R"); suppressMessages({library(ggplot2)})
LAMBDA <- Sys.getenv("MODEL_LAMBDA", "0"); SFX <- if (LAMBDA == "0") "" else paste0("_", LAMBDA); MD <- file.path(PREP, paste0("models", SFX)); IN <- file.path(RES, paste0("models", SFX)); OUT <- file.path(RES, paste0("cross_order", SFX)); dir.create(file.path(OUT, "figures"), recursive = TRUE, showWarnings = FALSE)
key <- c("dataset", "programme", "metric", "q"); q25 <- function(v) as.numeric(quantile(v, .25, na.rm = TRUE)); q75 <- function(v) as.numeric(quantile(v, .75, na.rm = TRUE))
fits <- fread(file.path(IN, "summary_by_fit.csv")); fits[, programme := as.character(programme)]
for (v in intersect(c("H", "F", "N", "A", "C", "K_within_predictors", "K_between_predictors", "K_total", "G_env", "net_env", "prop_within", "prop_between", "prop_total"), names(fits))) fits[, (v) := suppressWarnings(as.numeric(get(v)))]   # undefined values were written as empty strings
# diagnostics straight from the checkpointed fits
dg <- rbindlist(lapply(list.files(MD, "\\.rds$", full.names = TRUE), function(f) { r <- readRDS(f); k <- r$key[, .(dataset, programme = as.character(programme), metric, q, sites, years, lags)]
  if (r$status != "ok") return(cbind(k, status = r$status))
  d <- r$diagnostics; R <- r$derived; D <- r$deviance
  cbind(k, status = "ok", contrasts = if (!is.null(r$contrasts)) r$contrasts else NA_integer_, lambda_max = if (!is.null(r$lambda)) max(r$lambda) else 0, n_combinations = d$n_combinations, extreme_share = d$extreme_share, identity_compensation = d$identity_compensation, R2_A = R[response == "A", R2_full], dR2_env_A = R[response == "A", dR2_env],
        R2_N = R[response == "N", R2_full], dR2_env_N = R[response == "N", dR2_env], D2_full_mean = mean(D$D2_full), D2_env_mean = if ("D2_env" %in% names(D)) mean(D$D2_env) else NA_real_) }), fill = TRUE)
x <- merge(dg, fits, by = key, all.x = TRUE)
x[, `:=`(relG = G_env / A, absN = abs(N), G_over_absN = G_env / abs(N))]; x[, G_exceeds_absN := G_env > absN]
x[, finite := status == "ok" & is.finite(G_env) & is.finite(prop_total) & is.finite(A)]; x[, single_contrast := contrasts %in% 1L]   # one pair of years: change terms are aliased with initial terms, contributions are not identifiable
 OVER <- 0.001; x[, overflow := status == "ok" & extreme_share > OVER]   # material overflow: more than 0.1% of combinations with overflowing fitted means (package diagnostic); kept, reported separately
cs <- x[finite == TRUE, .(orders = uniqueN(q)), by = .(dataset, programme, metric)][orders == 3L]; x[, cross_order_set := paste(dataset, programme, metric) %in% cs[, paste(dataset, programme, metric)]]
setorderv(x, key); fwrite(x, file.path(OUT, "programme_level_results.csv"))
cat("fits:", nrow(x), "| ok:", sum(x$status == "ok"), "| ok but contributions undefined (overflow):", sum(x$status == "ok" & !x$finite), "| cross-order set:", nrow(cs), "metacommunity-dimension pairs\n"); print(cs[, .N, by = .(dataset, metric)])
ov <- x[cross_order_set == TRUE, .(any_overflow = any(overflow)), by = .(dataset, programme, metric)]; x <- merge(x, ov, by = c("dataset", "programme", "metric"), all.x = TRUE); x[is.na(any_overflow), any_overflow := FALSE]
fwrite(x, file.path(OUT, "programme_level_results.csv"))
cat("cross-order metacommunity-dimension pairs with material overflow at some order:", nrow(ov[any_overflow == TRUE]), "of", nrow(ov), "\n")
grad <- x[cross_order_set == TRUE][, cls := cut(extreme_share, c(-1, 0, 0.001, 0.01, 0.05, 1), labels = c("0", "<=0.1%", "0.1-1%", "1-5%", ">5%"))][, .(fits = .N, median_relG = median(relG), q75_relG = q75(relG), q90_relG = as.numeric(quantile(relG, .9)), share_relG_above_1 = mean(relG > 1)), by = .(overflow_share_class = cls)][order(overflow_share_class)]
fwrite(grad, file.path(OUT, "diagnostic_overflow_vs_contributions.csv")); print(grad)
S <- list(all_fits = x[cross_order_set == TRUE], no_overflow = x[cross_order_set == TRUE & any_overflow == FALSE]); s <- S$no_overflow
Q <- c(relG = "G_env / A (fitted gross environmental contribution / observed gross change)", prop_within = "compensation within predictors (share of G_env)", prop_between = "compensation between predictors (share of G_env)", prop_total = "total compensation (share of G_env)", absN = "|N| observed net change", G_env = "G_env gross environmental contribution")
summ <- function(s, subset) {
  byq <- rbindlist(lapply(names(Q), function(v) s[, .(quantity = v, n = sum(is.finite(get(v))), median = median(get(v), na.rm = TRUE), q25 = q25(get(v)), q75 = q75(get(v))), by = .(dataset, metric, q)]))
  rel <- s[, .(quantity = "share with G_env > |N|", n = .N, median = mean(G_exceeds_absN), q25 = NA_real_, q75 = NA_real_), by = .(dataset, metric, q)]
  sp <- s[, .(quantity = "Spearman correlation |N| vs G_env", n = .N, median = suppressWarnings(cor(absN, G_env, method = "spearman")), q25 = NA_real_, q75 = NA_real_), by = .(dataset, metric, q)]
  byq <- rbind(byq, rel, sp); byq[, subset := subset]
  w <- dcast(s, dataset + programme + metric ~ q, value.var = names(Q))
  pd <- rbindlist(lapply(names(Q), function(v) rbindlist(lapply(list(c(3, 2), c(4, 2), c(4, 3)), function(p) { w2 <- copy(w); w2[, d := get(paste0(v, "_", p[1])) - get(paste0(v, "_", p[2]))]
    w2[, .(quantity = v, contrast = paste0("q", p[1], " - q", p[2]), n = sum(is.finite(d)), median_difference = median(d, na.rm = TRUE), q25 = q25(d), q75 = q75(d), n_increase = sum(d > 0, na.rm = TRUE), n_decrease = sum(d < 0, na.rm = TRUE)), by = .(dataset, metric)] }))))
  pd[, subset := subset]; list(byq = byq, pd = pd) }
r1 <- summ(S$all_fits, "all fits"); r2 <- summ(S$no_overflow, "no material overflow (<= 0.1% of combinations) at any order")
byq <- rbind(r1$byq, r2$byq); setorder(byq, subset, dataset, metric, quantity, q); fwrite(byq, file.path(OUT, "summary_by_order.csv"))
pd <- rbind(r1$pd, r2$pd); setorder(pd, subset, dataset, metric, quantity, contrast); fwrite(pd, file.path(OUT, "paired_differences_between_orders.csv"))
# --- paired cross-order plots
lab <- c(log_relG = "log10(G_env / A)", prop_within = "Within-predictor\ncompensation", prop_between = "Between-predictor\ncompensation", prop_total = "Total\ncompensation")
s[, log_relG := log10(relG)]
for (m in c("incidence", "relative")) {
  d <- melt(s[metric == m, c("dataset", "programme", "q", names(lab)), with = FALSE], id.vars = c("dataset", "programme", "q"), variable.name = "quantity"); d[, quantity := factor(quantity, names(lab), lab)]
  md <- d[, .(med = median(value, na.rm = TRUE), lo = q25(value), hi = q75(value)), by = .(dataset, quantity, q)]; nn <- s[metric == m, .(n = uniqueN(programme)), by = dataset]; d <- merge(d, nn, by = "dataset"); md <- merge(md, nn, by = "dataset")
  d[, panel := sprintf("%s (n = %d)", toupper(dataset), n)]; md[, panel := sprintf("%s (n = %d)", toupper(dataset), n)]
  g <- ggplot(d, aes(q, value, group = programme)) + geom_line(colour = "grey70", alpha = 0.45, linewidth = 0.3) + geom_point(colour = "grey60", alpha = 0.5, size = 0.6) +
    geom_errorbar(data = md, aes(x = q, ymin = lo, ymax = hi), inherit.aes = FALSE, width = 0.12, colour = "#0072B2", linewidth = 0.8) + geom_line(data = md, aes(q, med, group = 1), inherit.aes = FALSE, colour = "#0072B2", linewidth = 1.1) +
    geom_point(data = md, aes(q, med), inherit.aes = FALSE, colour = "#0072B2", size = 2.2) + facet_wrap(panel ~ quantity, scales = "free_y", nrow = 2, labeller = label_wrap_gen(multi_line = TRUE)) + scale_x_continuous(breaks = 2:4, name = "Zeta order (occupancy)") +
    labs(y = NULL, title = sprintf("Environmental contributions and compensation across orders, %s", if (m == "incidence") "incidence" else "relative abundance"), caption = sprintf("Grey: one metacommunity (fits at orders 2, 3 and 4, no material overflow at any order; %d with overflow not drawn, see CSV). Blue: median and interquartile range. In sample, descriptive.", nrow(ov[any_overflow == TRUE & metric == m]))) +
    theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"))
  ggsave(file.path(OUT, "figures", sprintf("paired_cross_order_%s.png", m)), g, width = 12, height = 6.5, dpi = 200) }
# --- weak net change versus fitted environmental contributions
s[, dim := factor(metric, c("incidence", "relative"), c("Incidence", "Relative abundance"))]; s[, Dataset := toupper(dataset)]
shares <- s[, .(lab = sprintf("q%d: G_env > |N| in %.0f%%", q[1], 100 * mean(G_exceeds_absN))), by = .(Dataset, dim, q)][, .(lab = paste(lab, collapse = "\n")), by = .(Dataset, dim)]
g <- ggplot(s[absN > 0 & G_env > 0], aes(absN, G_env, colour = factor(q))) + geom_abline(linetype = 2, colour = "grey50") + geom_point(alpha = 0.6, size = 1.3) + scale_x_log10() + scale_y_log10() +
  geom_text(data = shares, aes(x = 0, y = Inf, label = lab), inherit.aes = FALSE, hjust = -0.05, vjust = 1.2, size = 2.6, colour = "grey25") +
  scale_colour_manual(values = c(`2` = "#0072B2", `3` = "#E69F00", `4` = "#D55E00"), name = "Zeta order") + facet_grid(Dataset ~ dim) +
  labs(x = "|N| observed net change (log scale)", y = "G_env fitted gross environmental contribution (log scale)", title = "Weak net change with substantial fitted environmental contributions", caption = sprintf("Dashed line: G_env = |N|. Points above it: the fitted contributions exceed the observed net change.\nOne point per metacommunity and order; %d metacommunity-dimension pairs with material overflow not drawn (in the CSV).", nrow(ov[any_overflow == TRUE]))) +
  theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"), legend.position = "bottom", plot.caption = element_text(hjust = 0))
ggsave(file.path(OUT, "figures", "scatter_absN_vs_Genv.png"), g, width = 10, height = 8, dpi = 200)
g2 <- ggplot(s[absN > 0 & relG > 0], aes(absN / A, relG, colour = factor(q))) + geom_abline(linetype = 2, colour = "grey50") + geom_point(alpha = 0.6, size = 1.3) + scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = c(`2` = "#0072B2", `3` = "#E69F00", `4` = "#D55E00"), name = "Zeta order") + facet_grid(Dataset ~ dim) +
  labs(x = "|N| / A  (observed net change relative to observed gross change, log)", y = "G_env / A  (fitted environmental contribution relative to observed gross change, log)", title = "Relative to the observed gross change", caption = "Dashed line: equal shares. One point per metacommunity and order.") +
  theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"), legend.position = "bottom")
ggsave(file.path(OUT, "figures", "scatter_relative_absN_vs_Genv.png"), g2, width = 10, height = 8, dpi = 200)
print(byq[quantity %in% c("relG", "prop_within", "prop_between", "prop_total", "share with G_env > |N|", "Spearman correlation |N| vs G_env")], digits = 3)
print(pd[quantity %in% c("relG", "prop_within", "prop_between", "prop_total")], digits = 3)
