# Compare the finest-consistent-resolution results with the family-level results, programme by programme (descriptive; no tests).
suppressMessages({library(data.table); library(ggplot2); library(ggrepel)}); B <- "dev/case_studies/tream_haase2023"; OUT <- file.path(B, "results_finest")
fam <- fread(file.path(B, "results_family", "programme_summary.csv")); fin <- fread(file.path(B, "results_finest", "programme_summary.csv")); tr <- fread(file.path(OUT, "taxonomic_resolution_adopted.csv")); dir.create(file.path(OUT, "figures"), showWarnings = FALSE)
qs <- c(grep("^slope_(richness|log_abundance|dissim_incidence|dissim_relative)_(pre|post)_(core|consistent)$", names(fam), value = TRUE), grep("^change_(H|F|N|A|C)_(inc|rel)_(pre|post)_(core|consistent)$", names(fam), value = TRUE))
long <- rbindlist(lapply(qs, function(q) data.table(programme = fam$programme, quantity = q, family = fam[[q]], finest = fin[[q]][match(fam$programme, fin$programme)])))
long[, `:=`(set = fifelse(grepl("_consistent$", quantity), "consistent", "core"), quantity = sub("_(core|consistent)$", "", quantity))]; long[, difference := finest - family]
long <- merge(long, tr[, .(programme, identical_to_family_level, adopted_share_species, adopted_share_genus, adopted_share_family_or_group, taxa_family, taxa_finest)], by = "programme")
fwrite(long, file.path(OUT, "comparison_family_vs_finest_by_programme.csv"))
sm <- long[is.finite(family) & is.finite(finest), .(programmes = .N, median_family = median(family), median_finest = median(finest), median_difference = median(difference), median_abs_difference = median(abs(difference)), correlation = if (.N > 2) cor(family, finest) else NA_real_,
  same_sign = mean(sign(family) == sign(finest))), by = .(quantity, set)]
fwrite(sm, file.path(OUT, "comparison_family_vs_finest_summary.csv")); print(sm[quantity %in% c("change_A_inc_post", "change_N_inc_post", "change_C_inc_post", "slope_richness_post", "slope_log_abundance_post", "slope_dissim_incidence_post", "slope_dissim_relative_post"), ], digits = 3)
lab <- c(change_A_inc_post = "Gross change after 2010 (incidence)", change_N_inc_post = "Net change after 2010 (incidence)", change_C_inc_post = "Compensation after 2010 (incidence)", slope_richness_post = "Richness slope after 2010", slope_log_abundance_post = "Log abundance slope after 2010", slope_dissim_incidence_post = "Incidence dissimilarity slope after 2010")
for (s in c("core", "consistent")) {
  d <- long[set == s & quantity %in% names(lab) & is.finite(family) & is.finite(finest)]; d[, quantity := factor(quantity, names(lab))]
  g <- ggplot(d, aes(family, finest)) + geom_abline(colour = "grey60", linetype = 2) + geom_point(aes(colour = identical_to_family_level), size = 2, alpha = 0.8) +
    geom_text_repel(data = d[!identical_to_family_level & abs(difference) > quantile(abs(difference), 0.85)], aes(label = programme), size = 2.3, max.overlaps = Inf, colour = "grey25", segment.colour = "grey75") +
    scale_colour_manual(values = c(`TRUE` = "grey55", `FALSE` = "#D55E00"), labels = c(`TRUE` = "same taxa as family level", `FALSE` = "finer taxa adopted"), name = NULL) +
    facet_wrap(~ quantity, scales = "free", labeller = labeller(quantity = lab)) + labs(x = "Family level", y = "Finest consistent resolution", title = paste("Finest versus family-level results,", s, "sites"), caption = "Dashed line: equal values. Descriptive; one point per programme.") +
    theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold", size = 8), legend.position = "bottom", plot.title = element_text(size = 11))
  ggsave(file.path(OUT, "figures", paste0("compare_family_vs_finest_", s, ".png")), g, width = 11, height = 7, dpi = 200)
}
