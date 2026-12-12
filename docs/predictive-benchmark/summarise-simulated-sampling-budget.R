# Rscript docs/predictive-benchmark/summarise-simulated-sampling-budget.R OUTPUT_DIR
out <- commandArgs(TRUE)[1L]
a <- utils::read.csv(file.path(out, "simulation-results.csv"))
# Operational tolerances for this simulation. Apply the same rule to every
# method and require performance to persist at every larger tested budget.
a$acceptable <- with(a, converged & reference_converged &
  ref_pred_rmse <= .005 & truth_pred_rmse <= ref_truth_pred_rmse + .0025 &
  position_ref_rmse <= .02 & spread_ref_rmse <= .02 &
  (is.na(active_coefficient_ref_rmse) |
     (active_coefficient_ref_rmse <= .02 &
      active_coefficient_truth_rmse <= ref_active_coefficient_truth_rmse + .01)))
metrics <- c("coverage", "truth_pred_rmse", "ref_truth_pred_rmse", "ref_pred_rmse",
             "position_ref_rmse", "spread_ref_rmse",
             "position_truth_rmse", "spread_truth_rmse",
             "active_coefficient_truth_rmse", "ref_active_coefficient_truth_rmse",
             "active_coefficient_ref_rmse", "position_coefficient_truth_rmse",
             "spread_coefficient_truth_rmse", "ref_position_coefficient_truth_rmse",
             "ref_spread_coefficient_truth_rmse", "shared", "ess")
keys <- c("scenario", "method", "budget")
cells <- split(a, a[keys], drop = TRUE)
summary <- do.call(rbind, lapply(cells, function(cell) {
  med <- vapply(cell[metrics], stats::median, numeric(1L), na.rm = TRUE)
  cbind(cell[1L, keys], replicates = nrow(cell), passes = sum(cell$acceptable),
        converged = sum(cell$converged), as.list(med))
}))
rownames(summary) <- NULL
summary <- summary[do.call(order, unname(summary[keys])), ]
utils::write.csv(summary, file.path(out, "simulation-summary.csv"), row.names = FALSE)
group <- split(summary, summary[c("scenario", "method")], drop = TRUE)
recommendations <- do.call(rbind, lapply(group, function(x) {
  pass <- x$passes / x$replicates
  candidate <- which(rev(cummin(rev(pass))) >= .90)[1L]
  cbind(x[1L, c("scenario", "method")], passing_budget = x$budget[candidate],
        pass_rate = pass[candidate], coverage = x$coverage[candidate],
        truth_rmse = x$truth_pred_rmse[candidate],
        true_active_coefficient_rmse = x$active_coefficient_truth_rmse[candidate])
}))
rownames(recommendations) <- NULL
utils::write.csv(recommendations, file.path(out, "budget-recovery.csv"), row.names = FALSE)
print(recommendations, row.names = FALSE)

# Compare every method with uniform draws on the same simulated communities.
matching <- c("scenario", "replicate", "budget")
b <- a[a$method == "uniform", c(matching, metrics, "acceptable")]
m <- merge(a[a$method != "uniform", ], b, by = matching, suffixes = c("", "_uniform"))
pairs <- split(m, m[keys], drop = TRUE)
contrasts <- do.call(rbind, lapply(pairs, function(x) {
  med_delta <- function(name) median(x[[name]] - x[[paste0(name, "_uniform")]], na.rm = TRUE)
  cbind(x[1L, keys], median_coverage_gain_pp = 100 * med_delta("coverage"),
    median_truth_rmse_change_pp = 100 * med_delta("truth_pred_rmse"),
    median_true_active_coef_rmse_change = med_delta("active_coefficient_truth_rmse"),
    median_position_effect_stability_change = med_delta("position_ref_rmse"),
    median_spread_effect_stability_change = med_delta("spread_ref_rmse"),
    median_change_in_shared_pp = 100 * med_delta("shared"),
    proportion_lower_truth_rmse = mean(x$truth_pred_rmse < x$truth_pred_rmse_uniform),
    pass_rate_change = mean(x$acceptable) - mean(x$acceptable_uniform))
}))
utils::write.csv(contrasts, file.path(out, "paired-sampler-comparisons.csv"), row.names = FALSE)

palette <- c(uniform = "#245348", space_filling = "#A06F31",
             species = "#806B98", environmental = "#388B8E")
labels <- c(uniform = "Uniform", space_filling = "Space filling",
            species = "Species informed", environmental = "Environmental balance")
scenarios <- c(known_independent = "Known coefficients, independent predictors",
               known_correlated = "Known coefficients, correlated predictors",
               community_contrasting = "Contrasting niche communities",
               community_correlated = "Correlated niche communities",
               community_sparse = "Low-sharing niche communities")
grDevices::pdf(file.path(out, "simulation-recovery.pdf"), width = 13, height = 4.8)
for (scenario in names(scenarios)) {
  cells <- summary[summary$scenario == scenario, ]
  if (!nrow(cells)) next
  blocks <- split(cells, cells$method)
  graphics::par(mfrow = c(1L, 3L), mar = c(4.5, 4.5, 1.5, .5), oma = c(0, 0, 2, 0))
  panel <- function(metric, limits, label, factor = 100) {
    plot(range(cells$budget), limits, type = "n", log = "x", xaxt = "n",
         xlab = "Triplets sampled", ylab = label)
    ticks <- unique(cells$budget)[seq(1L, length(unique(cells$budget)), by = 2L)]
    axis(1L, at = ticks, labels = format(ticks, big.mark = ",", trim = TRUE))
    for (name in names(blocks)) {
      d <- blocks[[name]]
      lines(d$budget, factor * d[[metric]], type = "b", lwd = 1.5, pch = 16, col = palette[name])
    }
  }
  panel("coverage", c(0, 100), "Median environmental coverage (%)")
  legend("bottomright", labels[names(blocks)], col = palette[names(blocks)],
         lty = 1L, pch = 16, bty = "n", cex = .85)
  limit <- c(0, 100 * max(cells$truth_pred_rmse, cells$ref_truth_pred_rmse))
  panel("truth_pred_rmse", limit, "Median prediction error against truth (pp)")
  abline(h = 100 * median(cells$ref_truth_pred_rmse), lty = 2L, col = "grey50")
  panel("position_ref_rmse", c(0, max(.02, cells$position_ref_rmse)),
        "Position effect error vs reference (logit)", factor = 1)
  abline(h = .02, lty = 2L, col = "grey50")
  mtext(scenarios[scenario], outer = TRUE, font = 2L)
}
invisible(grDevices::dev.off())
