# Invoked in fresh processes by memory.py.
library(multisite)
args <- commandArgs(TRUE)
stopifnot(length(args) == 6L)
sites <- as.integer(args[1L])
predictors <- as.integer(args[2L])
order <- as.integer(args[3L])
draws <- as.integer(args[4L])
sampling <- args[5L]
replicate <- as.integer(args[6L])
seed <- 517L + replicate
sim <- simulate_metacommunity(sites, 60L, seed = seed)
environment <- withr::with_seed(seed + 500L, {
  x <- matrix(rnorm(sites * predictors), nrow = sites)
  x[, 1L] <- sim$env[[1L]]
  as.data.frame(x)
})
stopifnot(nrow(environment) == nrow(sim$comm))
if (sampling == "baseline") {
  actual <- 0L
  compact <- FALSE
  converged <- NA
  seconds <- 0
} else {
  elapsed <- system.time(model <- msgdum(
    sim$comm, environment, order = order, sampling = sampling, n_sets = draws,
    position = "linear", ridge = 0, seed = seed
  ))[["elapsed"]]
  actual <- nrow(model$training$design$idx)
  compact <- inherits(model$training$design, "ugdm_compact_position_design")
  converged <- isTRUE(model$engine$converged)
  seconds <- unname(elapsed)
}
cat(paste(c(sites, predictors, order, draws, sampling, replicate, actual, compact, converged, seconds),
          collapse = ","), "\n", sep = "")
