# The package's existing dense and compact optimisers use the same objective.
# This driver supplies the sampled groups explicitly to preserve nested prefixes.
dm <- coords_dist(coordinates, lonlat = TRUE)
sites <- nrow(community)
native <- ms$.gdum_prepare_position(environment, matrix(c(1L, 2L), nrow = 1L), dm,
                                     reference = NULL, position = "linear")
basis <- native$base
compact <- ms$.gdum_compact_design(native$design, basis, environment, dm,
                                  matrix(c(1L, 2L), nrow = 1L))

make_groups <- function(k, budget, seed, exact = FALSE) {
  if (exact) ms$gdum_pairs_cpp(sites) else
    withr::with_seed(seed, ms$uniform_model_sets_cpp(sites, k, as.integer(budget)))
}

response_for <- function(groups) {
  y <- ms$.gdum_group_response(community, groups, "relative")
  stopifnot(all(y$keep), all(y$trials == 1))
  y$y
}

compact_for <- function(groups) {
  design <- compact
  design$idx <- groups
  design$order <- ncol(groups)
  design
}

score <- function(design, y, coef, size = length(y)) {
  # Score in chunks to keep vectors for the large training design bounded.
  deviance <- squared_error <- predicted_sum <- null_deviance <- 0
  baseline <- mean(y[seq_len(size)])
  for (first in seq.int(1L, size, by = 1000000L)) {
    rows <- seq.int(first, min(size, first + 999999L))
    data <- design
    data$idx <- design$idx[rows, , drop = FALSE]
    prediction <- ms$.gdum_stream_predict(data, coef)
    observed <- y[rows]
    unit <- rep(1, length(rows))
    deviance <- deviance + ms$.binom_dev(observed, prediction, unit)
    null_deviance <- null_deviance + ms$.binom_dev(observed, rep(baseline, length(rows)), unit)
    squared_error <- squared_error + sum((observed - prediction)^2)
    predicted_sum <- predicted_sum + sum(prediction)
  }
  c(D2 = if (null_deviance > 0) 1 - deviance / null_deviance else NA_real_,
    RMSE = sqrt(squared_error / size), mean_prediction = predicted_sum / size,
    response_mean = baseline, null_deviance = null_deviance / size)
}

effect_tables <- function(engine, design, k) {
  # msgdum_effects() reads only the stored basis and fitted coefficients.
  small <- structure(
    list(training = list(design = design), engine = engine, settings = list(environment = environment)),
    class = "msgdum"
  )
  effects <- msgdum_effects(small, n_grid = 101)
  z <- seq(0, 1, length.out = 101L)
  B <- stats::predict(design$dist_basis, z)[, seq_len(3L), drop = FALSE]
  spread_columns <- 1L + 3L * ncol(environment) + seq_len(3L)
  stopifnot(grepl("^distance", names(engine$coef)[spread_columns]))
  geo <- data.frame(
    predictor = "Geographic distance", order = k,
    gradient = design$dist_range[1] + z * diff(design$dist_range),
    transformation = drop(sweep(B, 2L, B[1L, ], "-") %*% engine$coef[spread_columns])
  )
  list(position = effects$position[c("predictor", "order", "estimate")],
       spread = rbind(effects$spread, geo))
}

fit_checkpoint <- function(k, budget, replicate) {
  file.path(checkpoints, sprintf("fit-%d-%.0f-%d.rds", k, budget, replicate))
}
fit_one <- function(k, budget, replicate, exact, evaluation, start) {
  before <- proc.time()[["elapsed"]]
  groups <- make_groups(k, budget, fit_seeds[max(1L, replicate)], exact)
  y <- response_for(groups)
  design <- if (ms$.gdum_use_compact(environment, budget)) {
    compact_for(groups)
  } else {
    ms$.gdum_prepare_position(environment, groups, dm, basis, "linear")$design
  }
  preparation <- proc.time()[["elapsed"]] - before
  stopifnot(identical(design$basis, compact$basis), identical(design$dist_range, compact$dist_range),
            identical(attributes(design$dist_basis), attributes(compact$dist_basis)))
  timed <- measure(function() {
    if (inherits(design, "ugdm_compact_position_design")) {
      ms$.gdum_stream_fit(design, y, trials = NULL, sampling_weights = NULL,
                          ridge = ridge, start = start, assessment = FALSE)
    } else {
      msgdum_fit_position(design, y, ridge = ridge, start = start)
    }
  })
  if (inherits(timed$value, "error")) stop(conditionMessage(timed$value))
  engine <- timed$value
  finite <- all(is.finite(engine$coef))
  assessed <- measure(function() {
    blank <- setNames(rep(NA_real_, 5), c("D2", "RMSE", "mean_prediction", "response_mean", "null_deviance"))
    if (!finite) return(list(training = blank, common = blank, evaluation_small = blank))
    common <- score(evaluation$design, evaluation$y, engine$coef)
    training <- if (exact) common else score(compact_for(groups), y, engine$coef)
    small <- if (k == 2L) blank else score(evaluation$design, evaluation$y, engine$coef, evaluation_sizes[1L])
    list(training = training, common = common, evaluation_small = small)
  })
  if (inherits(assessed$value, "error")) stop(conditionMessage(assessed$value))
  list(order = k, budget = budget, replicate = replicate, exact = exact,
       converged = isTRUE(engine$converged) && finite, finite = finite,
       constant = isTRUE(engine$constant), projected_gradient = engine$projected_gradient,
       sampling_seed = if (exact) NA_integer_ else fit_seeds[replicate],
       fitting_seconds = timed$elapsed, preparation_seconds = preparation,
       scoring_seconds = assessed$elapsed, warnings = c(timed$warnings, assessed$warnings),
       scores = assessed$value, effects = if (finite) effect_tables(engine, design, k),
       engine = if (finite) engine, status = "fitted")
}

requested_orders <- Sys.getenv("MULTISITE_EPA_VALIDATION_ORDERS")
fit_orders <- if (nzchar(requested_orders)) {
  selected <- as.integer(strsplit(requested_orders, ",", fixed = TRUE)[[1L]])
  stopifnot(all(selected %in% orders), !anyDuplicated(selected))
  selected
} else orders

requested_repetitions <- Sys.getenv("MULTISITE_EPA_VALIDATION_REPETITIONS")
fit_repetitions <- if (nzchar(requested_repetitions)) {
  selected <- as.integer(strsplit(requested_repetitions, ",", fixed = TRUE)[[1L]])
  stopifnot(all(selected %in% seq_along(fit_seeds)), !anyDuplicated(selected))
  selected
} else seq_along(fit_seeds)

# Serialize the two largest order-three workloads when splitting repetitions on
# this host. This controls concurrent memory use without changing any budget.
with_fit_lock <- function(serialize, action) {
  if (!serialize) return(action())
  lock <- file.path(checkpoints, "largest-fit.lock")
  owner <- file.path(lock, "pid")
  while (!dir.create(lock, showWarnings = FALSE)) {
    if (file.exists(owner)) {
      pid <- suppressWarnings(as.integer(readLines(owner, n = 1L)))
      if (length(pid) == 1L && !is.na(pid) && pid > 0L &&
          system2("kill", c("-0", pid), stdout = FALSE, stderr = FALSE) != 0L) {
        unlink(lock, recursive = TRUE)
      }
    }
    Sys.sleep(2)
  }
  writeLines(as.character(Sys.getpid()), owner)
  on.exit(unlink(lock, recursive = TRUE))
  action()
}

for (k in fit_orders) {
  grid <- unique(budget_grid[budget_grid$order == k & is.finite(budget_grid$budget),
                             c("budget", "exact")])
  grid <- grid[order(grid$budget), ]
  evaluation_budget <- if (k == 2L) choose(sites, 2) else max(evaluation_sizes)
  evaluation_groups <- make_groups(k, evaluation_budget, 56122L + k, exact = k == 2L)
  evaluation <- list(design = compact_for(evaluation_groups), y = response_for(evaluation_groups))
  rm(evaluation_groups)
  warm <- vector("list", 5L)
  for (i in seq_len(nrow(grid))) {
    budget <- grid$budget[i]
    exact <- grid$exact[i]
    repetitions <- if (exact) intersect(fit_repetitions, 1L) - 1L else fit_repetitions
    for (replicate in repetitions) {
      file <- fit_checkpoint(k, budget, replicate)
      if (file.exists(file)) {
        result <- readRDS(file)
      } else {
        message("Order ", k, " | groups ", format(budget, scientific = FALSE), " | repetition ", replicate)
        largest <- k == 3L && budget >= tail(grid$budget, 2L)[1L]
        attempt <- with_fit_lock(largest, function() {
          measure(function() {
            ms$.coverage_check_size(budget, k)
            fit_one(k, budget, replicate, exact, evaluation, warm[[max(1L, replicate)]])
          })
        })
        result <- if (inherits(attempt$value, "error")) {
          list(order = k, budget = budget, replicate = replicate, exact = exact,
               converged = FALSE, finite = FALSE, warnings = attempt$warnings,
               status = "error", error = conditionMessage(attempt$value))
        } else attempt$value
        result$total_seconds <- attempt$elapsed
        result$warnings <- unique(c(result$warnings, attempt$warnings))
        save_checkpoint(result, file)
        message("  ", result$status, " | converged ", result$converged,
                " | seconds ", round(attempt$elapsed, 2))
        rm(attempt)
        gc()
      }
      if (isTRUE(result$converged)) warm[[max(1L, replicate)]] <- result$engine
    }
  }
  rm(evaluation)
  gc()
}
