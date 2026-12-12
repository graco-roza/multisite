# Run from the repository root with the benchmark version of multisite installed.
# Usage: Rscript docs/predictive-benchmark/epa-order3-parameter-stability.R OUTPUT_DIR
out <- commandArgs(trailingOnly = TRUE)[1L]
stopifnot(length(out) == 1L, !is.na(out))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source("docs/predictive-benchmark/data.R")
source("docs/predictive-benchmark/models.R")
source("docs/predictive-benchmark/epa-coverage-large-fit.R")

budgets <- utils::read.csv(
  "docs/predictive-benchmark/results/epa-order3-coverage/coverage-deviance.csv"
)
epa <- benchmark_data("epa", out)
n <- nrow(epa$community)
environment <- make_recipe(epa$environment, seq_len(n))$values
distance <- multisite::coords_dist(as.matrix(epa$coordinates), lonlat = TRUE)
pair_distances <- stats::as.dist(distance)
common <- budgets$triplets[1L]
set.seed(120124L)
sampler <- multisite:::coverage_sampler_cpp(n, 3L, lchoose(n, 3L))
sets <- multisite:::coverage_draw_cpp(sampler, max(budgets$triplets))

fits <- vector("list", nrow(budgets))
previous <- NULL
for (i in seq_len(nrow(budgets))) {
  target <- budgets$target_pct[i]
  checkpoint <- file.path(out, sprintf("fit-%02d.rds", target))
  if (file.exists(checkpoint)) {
    fit <- readRDS(checkpoint)
  } else {
    message("Fitting ", target, "% with ", budgets$triplets[i], " triplets")
    fit <- memory_safe_fit(sets[seq_len(budgets$triplets[i]), , drop = FALSE], common, previous)
    saveRDS(fit, checkpoint)
  }
  message(sprintf("%d%% converged: %s, deviance explained: %.5f%%, fit: %.1f s",
                  target, fit$fit$converged, fit$in_sample * 100, fit$seconds))
  # The same prefixes and model should reproduce the earlier scores. The
  # optimizer can stop at slightly different points with different starts.
  stopifnot(abs(fit$in_sample * 100 - budgets$explained_deviance_pct[i]) < .002,
            abs(fit$common * 100 - budgets$common_deviance_pct[i]) < .002)
  fits[[i]] <- fit
  previous <- if (isTRUE(fit$fit$converged)) fit$fit$coef else NULL
  invisible(gc())
}

coefficients <- do.call(cbind, lapply(fits, function(x) x$fit$coef))
colnames(coefficients) <- paste0("coverage_", budgets$target_pct)
utils::write.csv(data.frame(term = rownames(coefficients), coefficients, row.names = NULL),
                 file.path(out, "coefficients.csv"), row.names = FALSE)

# Evaluate every fit in the same design so the comparison uses identical
# environmental combinations. Centre term effects on those triplets to
# compare their variation independently of their overall offsets.
reference <- native_design(environment, sets[seq_len(common), , drop = FALSE], distance)
layout <- multisite:::.position_layout(reference$position, TRUE)
stopifnot(identical(rownames(coefficients), colnames(layout$X)))
p <- ncol(environment)
effect_groups <- c(
  setNames(lapply(seq_len(p), function(j) layout$dir[(3L * j - 2L):(3L * j)]),
           paste0(names(environment), "_spread")),
  setNames(lapply(seq_len(p), function(j) layout$pos[(3L * j - 2L):(3L * j)]),
           paste0(names(environment), "_position")),
  list(geographic_spread = tail(layout$dir, 3L))
)
predictors <- c(rep(names(environment), 2L), "Geographic distance")
components <- c(rep("Spread", p), rep("Position", p), "Geography")
predictions <- stats::plogis(layout$X %*% coefficients)
final <- ncol(coefficients)
rms <- function(x) sqrt(colMeans(x^2))
difference <- function(x) sweep(x, 1L, x[, final], "-")
effects <- do.call(rbind, lapply(seq_along(effect_groups), function(j) {
  idx <- effect_groups[[j]]
  effect <- layout$X[, idx, drop = FALSE] %*% coefficients[idx, , drop = FALSE]
  effect <- sweep(effect, 2L, colMeans(effect), "-")
  data.frame(target_pct = budgets$target_pct, predictor = predictors[j],
    component = components[j], rms_change_logit = rms(difference(effect)),
    effect_sd_at_80 = stats::sd(effect[, final]))
}))
utils::write.csv(effects, file.path(out, "predictor-effect-stability.csv"), row.names = FALSE)
summary <- data.frame(target_pct = budgets$target_pct, triplets = budgets$triplets,
  converged = vapply(fits, function(x) x$fit$converged, TRUE),
  model_prediction_rmse_pp = 100 * rms(difference(predictions)),
  max_prediction_change_pp = 100 * apply(abs(difference(predictions)), 2L, max),
  position_coefficient_change = rms(difference(coefficients[layout$pos, , drop = FALSE])),
  spread_coefficient_change = rms(difference(coefficients[layout$dir, , drop = FALSE])),
  strongest_effect_change_logit = unname(tapply(effects$rms_change_logit, effects$target_pct, max)))
utils::write.csv(summary, file.path(out, "parameter-stability-summary.csv"), row.names = FALSE)
print(summary, row.names = FALSE)
