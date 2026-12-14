# Rscript .../simultaneous/plan.R CHECKPOINTS development
library(multisite)
root <- "docs/adaptive-sampling/information-budget/simultaneous"
source(file.path(root, "design.R"))
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L, args[2L] %in% c("development", "validation"))
store <- normalizePath(args[1L], mustWork = FALSE)
cohort <- args[2L]
dir.create(store, recursive = TRUE, showWarnings = FALSE)
file <- file.path(store, paste0("plans-", cohort, ".rds"))
temp <- paste0(file, ".tmp")
grid <- campaign_grid(cohort)
methods <- c("pointwise", "bonferroni", "gaussian")

plans <- lapply(seq_len(nrow(grid)), function(i) {
  row <- grid[i, ]
  if (i %% 50L == 1L) message(cohort, " pilot ", i, "/", nrow(grid))
  sim <- simulate_simultaneous(row, row$seed)
  p <- suppressWarnings(msgdum_information(
    sim$community, sim$environment, order = row$order, pilot_sets = 4096L,
    tolerance = .05, level = .95, safety = 1, exact_limit = 0,
    seed = row$seed + row$order * 5000L, method = methods
  ))
  stopifnot(all(p$summary$model_fits == 0L))
  list(scenario = row, summaries = p$summary, critical = p$critical,
       terms = p$terms, richness = rowSums(sim$community > 0),
       occupancy = colSums(sim$community > 0))
})
saveRDS(plans, temp)
stopifnot(file.rename(temp, file))
jobs <- do.call(rbind, lapply(plans, function(p) {
  d <- p$summaries
  cost <- d$recommended_sets[is.finite(d$recommended_sets)]
  data.frame(id = p$scenario$id, order = p$scenario$order,
             total = d$possible[1L], cost = if (length(cost)) min(cost) else Inf)
}))
utils::write.csv(jobs, file.path(store, paste0("jobs-", cohort, ".csv")), row.names = FALSE)
utils::write.csv(scenario_design(), file.path(root, "design.csv"), row.names = FALSE)
