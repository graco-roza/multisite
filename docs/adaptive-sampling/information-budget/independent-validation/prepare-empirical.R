# Rscript prepare-empirical.R CHECKPOINTS AUSPlots_CSV_DIRECTORY
library(multisite)
root <- "docs/adaptive-sampling/information-budget"
source(file.path(root, "empirical-data.R"))
args <- commandArgs(TRUE)
store <- normalizePath(args[1L], mustWork = TRUE)
stopifnot(file.exists(file.path(store, "frozen.rds")))
examples <- list(EPA = lakes(), southwest = southwest_plants(), AusPlots = ausplots(args[2L]))
cases <- do.call(rbind, lapply(seq_along(examples), function(j) {
  key <- names(examples)[j]
  d <- examples[[j]]
  path <- file.path(store, paste0("empirical-", key, "-data.rds"))
  saveRDS(d, path)
  data.frame(community_id = paste0("empirical-", key), scenario = key, cohort = "empirical",
    replicate = 1L, seed = 6300000L + 100L * j, sites = nrow(d$community),
    predictors = ncol(d$environment), data_path = path)
}))
saveRDS(cases, file.path(store, "empirical-communities.rds"))
