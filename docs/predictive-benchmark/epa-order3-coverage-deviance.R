# Run from the repository root with the benchmark version of multisite installed.
# Usage: Rscript docs/predictive-benchmark/epa-order3-coverage-deviance.R OUTPUT_DIR
out <- commandArgs(trailingOnly = TRUE)[1L]
stopifnot(length(out) == 1L, !is.na(out))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source("docs/predictive-benchmark/data.R")
source("docs/predictive-benchmark/models.R")
source("docs/predictive-benchmark/epa-coverage-large-fit.R")

epa <- benchmark_data("epa", out)
n <- nrow(epa$community)
environment <- make_recipe(epa$environment, seq_len(n))$values
distance <- multisite::coords_dist(as.matrix(epa$coordinates), lonlat = TRUE)
pair_distances <- stats::as.dist(distance)
geo_scale <- c(mean(pair_distances), stats::sd(pair_distances))
scaled <- multisite:::.coverage_scaling(environment)$environment
order <- 3L
targets <- seq(20L, 80L, by = 10L)
tolerance <- .25
seed <- 120123L
reference <- withr::with_seed(seed, {
  multisite:::coverage_reference_cpp(n, order, 10000L)
})
reference_space <- multisite:::.coverage_space(scaled, reference, distance, geo_scale)
batch_size <- multisite:::.coverage_batch_rows(scaled, order, distance)
target_counts <- ceiling(nrow(reference_space) * targets / 100)

# Compare each fitted model on its own training rows and on the same initial
# training subset, whose response distribution and null deviance stay fixed.
evaluate <- function(sets, common, previous) {
  timed <- proc.time()[["elapsed"]]
  y <- get_response(epa$community, sets, epa$type)[, "total"]
  base <- multisite::msgdum_design(environment, sets, dist_matrix = distance,
                                   dist_range = range(pair_distances))
  design <- multisite::msgdum_position_design(base, environment, "nonlinear")
  rm(base)
  # This fit only needs the columns and metadata used by the package engine.
  design[c("mean_position", "position_variance", "outside")] <- NULL
  invisible(gc())
  fit <- multisite::msgdum_fit_position(design, y, ridge = .001, start = previous)
  fixed <- seq_len(common)
  fixed_eta <- fit$coef[1L] +
    drop(design$dir[fixed, , drop = FALSE] %*% fit$coef[seq_len(ncol(design$dir)) + 1L])
  geo_start <- ncol(design$dir) + 1L
  fixed_eta <- fixed_eta +
    drop(design$geo[fixed, , drop = FALSE] %*% fit$coef[geo_start + seq_len(ncol(design$geo))])
  position_start <- geo_start + ncol(design$geo)
  fixed_eta <- fixed_eta +
    drop(design$pos[fixed, , drop = FALSE] %*% fit$coef[position_start + seq_len(ncol(design$pos))])
  observed <- y[fixed]
  predicted <- stats::plogis(fixed_eta)
  dev_explained <- function(response, prediction) {
    oracle <- dev(response, response)
    null <- dev(response, mean(response)) - oracle
    if (null > 1e-10) 1 - (dev(response, prediction) - oracle) / null else NA_real_
  }
  list(fit = fit, in_sample = fit$D2, common = dev_explained(observed, predicted),
       seconds = proc.time()[["elapsed"]] - timed)
}

covered_by <- function(groups, uncovered) {
  if (!length(uncovered)) return(logical())
  space <- multisite:::.coverage_space(scaled, groups, distance, geo_scale)
  points <- reference_space[uncovered, , drop = FALSE]
  search <- multisite:::.coverage_search_space(space)
  if (is.null(search)) multisite:::.coverage_nearest(space, points, search) <= tolerance
  else multisite:::.coverage_inside(space, points, search, tolerance)
}

# One seeded stream of unique uniform triplets. At each threshold find the
# shortest prefix of the current block that covers enough reference points.
checkpoints <- file.path(out, "coverage-deviance.csv")
result <- data.frame()
drawn <- list()
uncovered <- seq_len(nrow(reference_space))
possible <- round(choose(n, order))
set.seed(seed + 1L)
sampler <- multisite:::coverage_sampler_cpp(n, order, lchoose(n, order))
used <- 0L
next_target <- 1L
last_fit <- NULL
common <- NULL
message(n, " lakes, ", ncol(environment), " predictors, order ", order)
while (next_target <= length(targets)) {
  count <- min(batch_size, possible - used)
  if (!count) stop("Ran out of combinations before the final coverage target.")
  block <- multisite:::coverage_draw_cpp(sampler, count)
  hits <- covered_by(block, uncovered)
  full_hits <- nrow(reference_space) - length(uncovered) + sum(hits)
  while (next_target <= length(targets) && full_hits >= target_counts[next_target]) {
    lower <- 1L
    upper <- nrow(block)
    need <- target_counts[next_target] - (nrow(reference_space) - length(uncovered))
    while (lower < upper) {
      midpoint <- (lower + upper) %/% 2L
      inside <- covered_by(block[seq_len(midpoint), , drop = FALSE], uncovered[hits])
      if (sum(inside) >= need) upper <- midpoint else lower <- midpoint + 1L
    }
    prefix <- block[seq_len(lower), , drop = FALSE]
    actual <- 1 - (length(uncovered) -
      sum(covered_by(prefix, uncovered[hits]))) / nrow(reference_space)
    sets <- do.call(rbind, c(drawn, list(prefix)))
    if (is.null(common)) common <- nrow(sets)
    message(sprintf("Fitting at %.2f%% coverage with %s triplets", 100 * actual, nrow(sets)))
    evaluated <- if (targets[next_target] == 80L) {
      memory_safe_fit(sets, common, NULL)
    } else {
      evaluate(sets, common, last_fit)
    }
    last_fit <- if (isTRUE(evaluated$fit$converged)) evaluated$fit$coef else NULL
    result <- rbind(result, data.frame(target_pct = targets[next_target],
      coverage_pct = 100 * actual, triplets = nrow(sets),
      explained_deviance_pct = 100 * evaluated$in_sample,
      common_deviance_pct = 100 * evaluated$common,
      converged = evaluated$fit$converged, fit_seconds = evaluated$seconds,
      common_gain_pp = NA_real_))
    result$common_gain_pp <- c(NA_real_, diff(result$common_deviance_pct))
    print(tail(result, 1L), row.names = FALSE)
    utils::write.csv(result, checkpoints, row.names = FALSE)
    rm(sets, evaluated)
    invisible(gc())
    next_target <- next_target + 1L
  }
  drawn[[length(drawn) + 1L]] <- block
  used <- used + count
  uncovered <- uncovered[!hits]
  message(sprintf("Sampling %s triplets, %.2f%% coverage", used,
                  100 * (1 - length(uncovered) / nrow(reference_space))))
}

deviance <- result[c("explained_deviance_pct", "common_deviance_pct")]
grDevices::pdf(file.path(out, "coverage-deviance.pdf"), width = 7, height = 4.5)
matplot(result$coverage_pct, deviance,
        ylim = c(floor(min(deviance)), ceiling(max(deviance))),
        type = "b", lty = c(2, 1), pch = c(1, 16), col = c("#777777", "#32675C"),
        xlab = "Environmental coverage (%)", ylab = "In-sample deviance explained (%)")
legend("bottomright", c("All triplets in each fit", "Common initial training triplets"),
       lty = c(2, 1), pch = c(1, 16), col = c("#777777", "#32675C"), bty = "n")
invisible(grDevices::dev.off())
writeLines(c(sprintf("Seed: %s", seed), sprintf("Predictors: %s", paste(names(environment), collapse = ", ")),
             trimws(capture.output(sessionInfo()), which = "right")),
           file.path(out, "session-info.txt"))
