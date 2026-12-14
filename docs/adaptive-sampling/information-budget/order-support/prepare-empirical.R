# Rscript prepare-empirical.R CHECKPOINTS AUSPlots_CSV_DIRECTORY
library(multisite)
root <- "docs/adaptive-sampling/information-budget"
source(file.path(root, "empirical-data.R"))
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
store <- normalizePath(args[1L], mustWork = TRUE)
stopifnot(file.exists(file.path(store, "simulation-calibration.rds")))
data <- list(EPA = lakes(), southwest = southwest_plants(), AusPlots = ausplots(args[2L]))
cases <- lapply(seq_along(data), function(j) {
  key <- names(data)[j]
  d <- data[[j]]
  path <- file.path(store, paste0("empirical-", key, "-data.rds"))
  saveRDS(d, path)
  k <- c(2L, 3L, 5L, 8L)
  data.frame(id = paste("empirical", key, paste0("k", k), sep = "-"),
             scenario = key, replicate = 1L, order = k, seed = 3750000L + j * 1000L + k,
             sites = nrow(d$community), predictors = ncol(d$environment),
             data_path = path)
})
saveRDS(do.call(rbind, cases), file.path(store, "empirical-cases.rds"))
