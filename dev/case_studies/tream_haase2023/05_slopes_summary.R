# Descriptive annual slopes before and after 2010, combined with gross/net change, compensation and coverage; scatterplots of post-2010 local slopes against post-2010 gross regional change.
# Slope = least-squares slope of the annual means on year within the window (at least 3 sampled years). No tests, no pooling.
suppressMessages({library(data.table); library(ggplot2); library(ggrepel)}); TAX <- Sys.getenv("TAXRES", "family"); R <- paste0("dev/case_studies/tream_haase2023/results_", TAX); UNIT <- if (TAX == "family") "families" else "taxa"
dir.create(file.path(R, "figures"), showWarnings = FALSE); cov <- fread(file.path(R, "coverage_table.csv")); csite <- fread(file.path(R, "consistent_sites.csv"))
loc <- rbind(fread(file.path(R, "annual_local.csv")), fread(file.path(R, "consistent_annual_local.csv")), fill = TRUE)
sp <- rbind(fread(file.path(R, "annual_spatial.csv")), fread(file.path(R, "consistent_annual_spatial.csv")), fill = TRUE)
wn <- rbind(fread(file.path(R, "window_change_allpairs.csv")), fread(file.path(R, "consistent_window_change_allpairs.csv")), fill = TRUE)
cv <- cov[window_years >= 1, .(programme, w = window_years)]; cv[, `:=`(p0 = 2010L - w, p1 = 2009L, q0 = 2010L, q1 = 2009L + w)]
ser <- rbind(melt(loc[, .(programme, set, year, richness, log_abundance)], id.vars = c("programme", "set", "year"), variable.name = "metric"),
             melt(sp[, .(programme, set, year, dissim_incidence, dissim_relative)], id.vars = c("programme", "set", "year"), variable.name = "metric"))[is.finite(value)]
ser <- merge(ser, cv, by = "programme"); ser[, window := fifelse(year >= p0 & year <= p1, "pre", fifelse(year >= q0 & year <= q1, "post", NA_character_))]; ser <- ser[!is.na(window)]
slope <- ser[, .(years = .N, mean = mean(value), slope = if (.N >= 3L) unname(coef(lm(value ~ year))[2]) else NA_real_), by = .(programme, set, metric, window)]
slope[, slope_rel := slope / mean]; fwrite(slope, file.path(R, "slopes_long.csv"))
# wide programme-level table
w1 <- dcast(slope, programme ~ metric + window + set, value.var = "slope", sep = "_"); setnames(w1, names(w1)[-1], paste0("slope_", names(w1)[-1]))
w1b <- dcast(slope[metric == "richness"], programme ~ window + set, value.var = "slope_rel", sep = "_"); setnames(w1b, names(w1b)[-1], paste0("slope_richness_pct_", names(w1b)[-1]))
yy <- dcast(slope[metric %in% c("richness", "dissim_incidence")], programme ~ metric + window + set, value.var = "years", sep = "_"); setnames(yy, names(yy)[-1], paste0("years_", names(yy)[-1]))
wn[, mk := fifelse(metric == "incidence", "inc", "rel")]
ch <- melt(wn, id.vars = c("programme", "set", "mk", "window"), measure.vars = c("H", "F", "N", "A", "K", "C", "mean_lag", "combinations"), variable.name = "q"); ch <- dcast(ch, programme ~ q + mk + window + set, value.var = "value", sep = "_")
setnames(ch, names(ch)[-1], paste0("change_", names(ch)[-1]))
out <- Reduce(function(a, b) merge(a, b, by = "programme", all.x = TRUE), list(cov, csite[, .(programme, consistent_sites, consistent_threshold)], w1, w1b, yy, ch))
setorder(out, -sites); fwrite(out, file.path(R, "programme_summary.csv")); cat("programme_summary.csv:", nrow(out), "programmes,", ncol(out), "columns\n")
# scatterplots: post-2010 slope of local richness / log abundance against post-2010 gross change (incidence, all pairs of dates in the post window)
mk <- function(set, nsites) { d <- out[, .(programme, n = get(nsites), A = get(paste0("change_A_inc_post_", set)), richness = get(paste0("slope_richness_post_", set)), `log abundance` = get(paste0("slope_log_abundance_post_", set)))]
  d <- melt(d[is.finite(A) & n > 0], id.vars = c("programme", "n", "A"), variable.name = "metric", value.name = "slope"); d[is.finite(slope)] }
lab <- c(richness = paste0("Local richness slope after 2010 (", UNIT, " per year)"), `log abundance` = "Local log abundance slope after 2010 (per year)")
for (s in list(c("core", "core_sites", "sites sampled in both windows"), c("consistent", "consistent_sites", "consistently sampled sites (>= 75% of sampled years in each window)"))) {
  d <- mk(s[1], s[2]); if (!nrow(d)) next; d[, metric := factor(metric, names(lab))]
  g <- ggplot(d, aes(A, slope)) + geom_hline(yintercept = 0, colour = "grey70") + geom_point(aes(size = n), colour = "#0072B2", alpha = 0.75) +
    geom_text_repel(aes(label = programme), size = 2.6, colour = "grey20", max.overlaps = Inf, box.padding = 0.3, segment.colour = "grey70", min.segment.length = 0.1) +
    facet_wrap(~ metric, scales = "free_y", labeller = labeller(metric = lab)) + scale_size_area(max_size = 9, breaks = c(5, 25, 100, 250), name = "Sites") +
    labs(x = "Gross regional compositional change after 2010 (H + F, incidence, all pairs of dates, order 2)", y = NULL, title = paste("Local trends and regional reorganisation after 2010:", s[3]), caption = "Descriptive; each point is one monitoring programme.") +
    theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"), plot.title = element_text(size = 11))
  ggsave(file.path(R, "figures", paste0("scatter_post_slopes_vs_gross_", s[1], ".png")), g, width = 12, height = 5.6, dpi = 200); cat(s[1], "points:", uniqueN(d$programme), "programmes\n")
}
