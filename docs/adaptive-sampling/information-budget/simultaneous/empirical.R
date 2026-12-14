# Rscript empirical.R CHECKPOINTS AUSPlots_CSV_DIRECTORY
library(multisite)
root <- "docs/adaptive-sampling/information-budget/simultaneous"
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
store <- normalizePath(args[1L], mustWork = TRUE)
stopifnot(file.exists(file.path(store, "frozen.rds")))
selected <- readRDS(file.path(store, "frozen.rds"))
stopifnot(nrow(selected) == 1L)

source(file.path(dirname(root), "empirical-data.R"))

datasets <- list(EPA = lakes(), southwest = southwest_plants(), AusPlots = ausplots(args[2L]))
plans <- list()
for (i in seq_along(datasets)) {
  name <- names(datasets)[i]
  d <- datasets[[i]]
  file <- file.path(store, paste0("empirical-", name, "-data.rds"))
  saveRDS(d, file)
  for (k in c(2L, 3L, 5L, 8L)) {
    seed <- 3150000L + i * 1000L + k
    p <- msgdum_information(d$community, d$environment, order = k,
      type = d$type, coordinates = d$coordinates, geographic = TRUE, lonlat = TRUE,
      safety = 1, exact_limit = 0, seed = seed, method = selected$method)
    case <- data.frame(id = paste("empirical", name, k, sep = "-"),
      scenario = name, replicate = 1L, order = k, seed = seed,
      sites = nrow(d$community), predictors = ncol(d$environment))
    plans[[length(plans) + 1L]] <- list(scenario = case, summaries = p$summary,
      terms = p$terms, critical = p$critical, data_path = file)
  }
}
saveRDS(plans, file.path(store, "plans-empirical.rds"))
jobs <- do.call(rbind, lapply(plans, function(p) data.frame(id = p$scenario$id,
  order = p$scenario$order, total = p$summaries$possible, cost = p$summaries$recommended_sets)))
jobs$cost[!is.finite(jobs$cost)] <- Inf
write.csv(jobs, file.path(store, "jobs-empirical.csv"), row.names = FALSE)
