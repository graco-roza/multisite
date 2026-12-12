# Fit the empirical model once, at a uniform budget selected from simulation.
# Rscript docs/predictive-benchmark/epa-final-from-simulation.R OUTPUT_DIR BUDGET
args <- commandArgs(TRUE)
out <- args[1L]
budget <- as.integer(args[2L])
stopifnot(length(out) == 1L, !is.na(out), length(budget) == 1L, is.finite(budget), budget > 0L)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (file.exists(file.path(out, "epa-final-model.rds"))) stop("The empirical final fit already exists.")

source("docs/predictive-benchmark/data.R")
source("docs/predictive-benchmark/models.R")
epa <- benchmark_data("epa", out)
n <- nrow(epa$community)
environment <- make_recipe(epa$environment, seq_len(n))$values
distance <- multisite::coords_dist(as.matrix(epa$coordinates), lonlat = TRUE)
seed <- 84013L
order <- 3L
sets <- withr::with_seed(seed, {
  multisite:::coverage_draw_cpp(multisite:::coverage_sampler_cpp(n, order, lchoose(n, order)), budget)
})
response <- multisite::msgdum_response(epa$community, sets, "relative")
stopifnot(all(response$keep))
design <- native_design(environment, sets, distance)
fit <- multisite::msgdum_fit_position(design$position, response$y, ridge = .001)
summary <- data.frame(sites = n, predictors = ncol(environment), order = order,
  triplets = budget, sites_represented = length(unique(as.vector(sets))), sampling = "uniform",
  seed = seed, in_sample_explained_deviance = fit$D2, converged = fit$converged)
saveRDS(list(fit = fit, sets = sets, summary = summary), file.path(out, "epa-final-model.rds"))
utils::write.csv(summary, file.path(out, "epa-final-summary.csv"), row.names = FALSE)
utils::write.csv(data.frame(term = names(fit$coef), estimate = unname(fit$coef)),
                 file.path(out, "epa-final-coefficients.csv"), row.names = FALSE)
print(summary, row.names = FALSE)
