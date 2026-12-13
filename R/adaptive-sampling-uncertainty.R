.coverage_wilson <- function(p, size, interval, exact) {
  if (exact) return(c(audit_mcse = 0, audit_lower = 1, audit_upper = 1))
  mcse <- sqrt(p * (1 - p) / size)
  z <- stats::qnorm((1 - interval) / 2, lower.tail = FALSE)
  weight <- z^2 / size
  mid <- (p + weight / 2) / (1 + weight)
  half <- z * sqrt(mcse^2 + weight / (4 * size)) / (1 + weight)
  c(audit_mcse = mcse, audit_lower = if (p == 0) 0 else max(0, mid - half),
    audit_upper = if (p == 1) 1 else min(1, mid + half))
}

# The final budget is the arithmetic mean of the repeated selections,
# rounded upwards and bounded by the population and the maximum budget.
.coverage_final_budget <- function(budgets, total, maximum) {
  stopifnot(length(budgets) > 0L, all(is.finite(budgets)), all(budgets > 0))
  min(total, maximum, ceiling(mean(budgets)))
}

# One repeated uniform sampling path. The path stops adaptively against its
# own independent reference population, records the stopping point, and then
# keeps sampling to the common evaluation budget `until` (a position in
# `grid`) so every repetition is measured on the same budgets.
.coverage_uncertainty_repeat <- function(r, seeds, environment, k, total, control, grid,
    reporting, checkpoints, force_exact, audit_space, distance, geo_scale, interval,
    extra, until = 0L) {
  n <- nrow(environment)
  sampler <- NULL
  on.exit(if (!is.null(sampler)) coverage_close_cpp(sampler))
  withr::with_seed(seeds[r, "sample"], {
    exact_only <- min(grid) == total
    if (!exact_only) {
      reference <- withr::with_seed(seeds[r, "reference"],
        coverage_reference_cpp(n, k, control$reference_sets))
      reference_space <- .coverage_space(environment, reference, distance, geo_scale)
      rm(reference)
      sampler <- coverage_sampler_cpp(n, k, lchoose(n, k))
      audit_best <- rep(Inf, nrow(audit_space))
      reference_hit <- rep(FALSE, nrow(reference_space))
      reference_index <- if (ncol(reference_space) >= 16L) .coverage_binary_index(reference_space)
      audit_state <- NULL
      batch_rows <- .coverage_batch_rows(environment, k, distance)
    }
    participation <- integer(n)
    previous_budget <- 0
    previous_coverage <- NA_real_
    stable <- 0L
    selected <- if (force_exact) total else NA_real_
    selected_at <- if (force_exact) length(grid) else NA_integer_
    termination <- if (force_exact) "complete_enumeration" else "maximum_budget"
    history <- vector("list", length(grid))
    line <- 0L
    for (position in seq_along(grid)) {
      budget <- grid[position]
      .coverage_check_size(budget, k)
      exact <- budget == total
      improvement <- NA_real_
      if (exact) {
        audit_best <- 0
        reference_coverage <- 1
        participation[] <- round(choose(n - 1L, k - 1L))
      } else {
        for (first in seq.int(previous_budget + 1, budget, by = batch_rows)) {
          new <- coverage_draw_cpp(sampler, min(batch_rows, budget - first + 1))
          sampled <- .coverage_space(environment, new, distance, geo_scale)
          participation <- participation + tabulate(new, nbins = n)
          if (is.null(reference_index)) {
            audit_best <- pmin(audit_best, .coverage_nearest(sampled, audit_space))
            reference_hit <- reference_hit |
              .coverage_nearest(sampled, reference_space) <= control$tolerance
          } else {
            audit_state <- .coverage_nearest_update(audit_space, sampled, audit_state)
            audit_best <- audit_state$best
            if (!all(reference_hit)) reference_hit <- .coverage_binary_index_update(
              reference_index, sampled, control$tolerance)
          }
        }
        reference_coverage <- mean(reference_hit)
        if (isTRUE(getOption("multisite.coverage.progress"))) {
          message(sprintf("Order %d, path %d, %s groups: reference %.2f%%, audit %.2f%%",
            k, r, format(budget, scientific = FALSE), 100 * reference_coverage,
            100 * mean(audit_best <= control$tolerance)))
        }
        rm(new, sampled)
      }
      if (budget %in% checkpoints) {
        improvement <- reference_coverage - previous_coverage
        stable <- if (!is.na(improvement) && abs(improvement) <= control$stability)
          stable + 1L else 0L
        previous_coverage <- reference_coverage
        if (is.na(selected)) {
          if (exact) {
            selected <- budget
            selected_at <- position
            termination <- "complete_enumeration"
          } else if (reference_coverage >= control$coverage &&
                     mean(participation > 0) >= control$site_coverage && stable >= control$patience) {
            selected <- budget
            selected_at <- position
            termination <- if (mean(audit_best <= control$tolerance) < control$coverage)
              "audit_coverage_failed" else "coverage_convergence"
          }
        }
      }
      if (budget %in% reporting) {
        metrics <- .coverage_metrics(audit_best, control$tolerance)
        wilson <- .coverage_wilson(metrics[["coverage"]], control$audit_sets, interval, exact)
        line <- line + 1L
        history[[line]] <- cbind(
          .coverage_history(k, budget, metrics, participation, improvement),
          replicate = r, reference_coverage = reference_coverage,
          as.list(wilson), audit_size = if (exact) 0L else control$audit_sets)
      }
      previous_budget <- budget
      # Continue past the stopping point: `extra` further budgets for this
      # path, and at least to the common evaluation budget.
      if (!is.na(selected_at) && (position >= max(min(length(grid), selected_at + extra), until) ||
          (position < length(grid) && grid[position + 1L] > .Machine$integer.max %/% k))) break
    }
    if (is.na(selected)) {
      selected <- max(checkpoints)
      selected_at <- match(selected, grid)
    }
    list(history = do.call(rbind, history[seq_len(line)]), end = position,
         selected_at = selected_at, selection = data.frame(
      order = k, replicate = r, selected_budget = selected, termination = termination,
      converged = termination %in% c("coverage_convergence", "complete_enumeration")))
  })
}

.coverage_uncertainty_order <- function(scaling, k, control, repeats, interval, budgets,
    distance = NULL, geo_scale = NULL, cluster = NULL, extra = 2L) {
  x <- scaling$environment
  n <- nrow(x)
  total <- round(choose(n, k))
  # Keep a first nonrepresentable checkpoint so reaching R's allocation limit
  # raises an error, even when the mathematical population is enormous.
  maximum <- min(control$max_sets, .Machine$integer.max %/% k + 1)
  checkpoints <- .coverage_budget_grid(control$min_sets, maximum, total, control$growth)
  force_exact <- total <= control$min_sets ||
    (control$exact_pairwise && k == 2L && total <= control$max_sets)
  if (force_exact) .coverage_check_size(total, k)
  grid <- checkpoints
  if (force_exact && length(grid) == 1L && total > 1) {
    # Enumeration is feasible, but evaluate a sampled budget below it so the
    # accumulation curve has an intermediate point.
    grid <- c(max(1, floor(total / control$growth)), grid)
  }
  if (!is.null(budgets)) {
    grid <- sort(unique(c(grid, .coverage_budget_grid(control$min_sets, maximum, total, control$growth, budgets))))
  }
  reporting <- if (is.null(budgets)) grid else sort(unique(c(
    .coverage_budget_grid(control$min_sets, maximum, total, control$growth, budgets),
    if (force_exact) total)))
  exact_only <- min(grid) == total
  if (!exact_only && any(c(control$audit_sets, control$reference_sets) * as.double(k) >
                         .Machine$integer.max)) {
    stop("The audit or reference budget and order exceed the supported set matrix size.", call. = FALSE)
  }
  seeds <- sample.int(.Machine$integer.max, 2 * repeats + 1)
  audit_space <- if (!exact_only) {
    audit <- withr::with_seed(seeds[1L], coverage_reference_cpp(n, k, control$audit_sets))
    .coverage_space(x, audit, distance, geo_scale)
  }
  repetition_seeds <- matrix(seeds[-1L], ncol = 2L,
                             dimnames = list(NULL, c("sample", "reference")))
  apply_repeats <- if (is.null(cluster) || exact_only) lapply else
    function(...) parallel::parLapplyLB(cluster, ..., chunk.size = 1L)
  run <- function(which, until) apply_repeats(which, .coverage_uncertainty_repeat,
    seeds = repetition_seeds, environment = x, k = k, total = total, control = control, grid = grid,
    reporting = reporting, checkpoints = checkpoints, force_exact = force_exact,
    audit_space = audit_space, distance = distance, geo_scale = geo_scale, interval = interval,
    extra = extra, until = until)
  out <- run(seq_len(repeats), 0L)
  # The common evaluation budget covers every selected budget plus `extra`
  # further checkpoints. Paths that stopped earlier are replayed from their
  # own seeds (an identical prefix) and continued to that common budget, so
  # early convergence cannot bias the accumulation curves.
  latest <- max(vapply(out, "[[", integer(1L), "selected_at"))
  supported <- sum(grid <= .Machine$integer.max %/% k)
  common <- max(match(reporting[1L], grid), min(supported, latest + extra))
  short <- which(vapply(out, "[[", integer(1L), "end") < common)
  if (length(short)) out[short] <- run(short, common)
  history <- do.call(rbind, lapply(out, "[[", "history"))
  history <- history[history$n_sets <= grid[common], , drop = FALSE]
  list(history = history, selection = do.call(rbind, lapply(out, "[[", "selection")),
       budgets = grid[seq_len(common)])
}

.coverage_uncertainty <- function(scaling, orders, controls, repeats, interval, budgets,
                                  distance, geo_scale, cores) {
  cluster <- NULL
  if (cores > 1L) {
    progress <- isTRUE(getOption("multisite.coverage.progress"))
    cluster_args <- list(names = min(cores, repeats))
    if (progress) cluster_args$outfile <- ""
    cluster <- withr::with_preserve_seed(do.call(parallel::makePSOCKcluster, cluster_args))
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    parallel::clusterCall(cluster, function(paths, rng, progress) {
      .libPaths(paths)
      do.call(RNGkind, as.list(rng))
      options(multisite.coverage.progress = progress)
      NULL
    }, .libPaths(), RNGkind(), progress)
  }
  out <- Map(function(k, control) .coverage_uncertainty_order(scaling, k, control,
    repeats, interval, budgets, distance, geo_scale, cluster), orders, controls)
  history <- do.call(rbind, lapply(out, "[[", "history"))
  rownames(history) <- NULL
  selection <- do.call(rbind, lapply(out, "[[", "selection"))
  rownames(selection) <- NULL
  list(history = history, summary = .coverage_mc_summary(history, interval),
       selection = selection, selection_summary = .coverage_budget_summary(selection, interval),
       budgets = stats::setNames(lapply(out, "[[", "budgets"), as.character(orders)),
       interval = interval, repeats = repeats, reference_type = "common_independent_audit")
}

.coverage_mc_summary <- function(history, interval = 0.95) {
  alpha <- (1 - interval) / 2
  metrics <- c("coverage", "site_coverage", "min_participation", "median_participation",
               "q95_distance", "max_distance")
  groups <- split(history, interaction(history$order, history$n_sets, drop = TRUE))
  out <- lapply(groups, function(d) {
    do.call(rbind, lapply(metrics, function(m) {
      z <- d[[m]]
      q <- stats::quantile(z, c(alpha, 1 - alpha), names = FALSE)
      data.frame(order = d$order[1L], n_sets = d$n_sets[1L], metric = m,
        mean = mean(z), median = stats::median(z), sd = stats::sd(z),
        lower = q[1L], upper = q[2L], mcse = stats::sd(z) / sqrt(length(z)),
        repeats = length(z))
    }))
  })
  out <- do.call(rbind, out)
  out <- out[order(out$order, out$metric, out$n_sets), ]
  rownames(out) <- NULL
  out
}

.coverage_budget_summary <- function(selection, interval = 0.95) {
  alpha <- (1 - interval) / 2
  groups <- split(selection, selection$order)
  out <- lapply(groups, function(d) {
    z <- d$selected_budget
    q <- stats::quantile(z, c(alpha, 1 - alpha), names = FALSE)
    data.frame(order = d$order[1L], mean_budget = ceiling(mean(z)),
      median_budget = stats::median(z), lower_budget = q[1L], upper_budget = q[2L],
      sd_budget = stats::sd(z), convergence_rate = mean(d$converged),
      cap_rate = mean(d$termination == "maximum_budget"),
      audit_failure_rate = mean(d$termination == "audit_coverage_failed"),
      repeats = length(z))
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}

# Thin a stored diagnostic space to bound memory. Coverage calculations never
# use the thinned copy; it only feeds the "space" plot.
.coverage_thin <- function(space, limit = 20000L) {
  if (is.null(space) || nrow(space) <= limit) return(space)
  space[unique(round(seq(1, nrow(space), length.out = limit))), , drop = FALSE]
}

# Draw the final independent uniform sample at the mean selected budget and
# audit it against a new independent reference population. The audit never
# changes the budget.
.coverage_final_sample <- function(scaling, k, control, selection, history, distance = NULL,
    geo_scale = NULL, transformed = TRUE, position = "nonlinear", spread_only = FALSE,
    raw_environment = NULL, keep_space = TRUE) {
  x <- scaling$environment
  N <- nrow(x)
  total <- round(choose(N, k))
  limit <- min(control$max_sets, total)
  budget <- .coverage_final_budget(selection$selected_budget, total, limit)
  tolerance <- control$tolerance
  space <- function(sets) .coverage_space(x, sets, distance, geo_scale)
  seeds <- sample.int(.Machine$integer.max, 2L)
  exact <- budget >= total
  audit <- audit_space <- NULL
  if (isTRUE(getOption("multisite.coverage.progress"))) {
    message(sprintf("Order %d, auditing a fresh sample of %s groups",
                    k, format(budget, scientific = FALSE)))
  }
  if (exact) {
    sets <- coverage_enumerate_cpp(N, k, total)
    audit_result <- .coverage_metrics(0, tolerance)
    raw <- .coverage_raw_audit(x, sets, distance = distance, geo_scale = geo_scale,
                               keep_space = keep_space)
  } else {
    if (any(c(budget, control$audit_sets) * as.double(k) > .Machine$integer.max)) {
      stop("The final budget and order exceed the supported set matrix size.", call. = FALSE)
    }
    sets <- withr::with_seed(seeds[1L], .coverage_sample(N, k, lchoose(N, k), budget))
    audit <- withr::with_seed(seeds[2L], coverage_reference_cpp(N, k, control$audit_sets))
    audit_space <- space(audit)
    raw <- .coverage_raw_audit(x, sets, audit_space, distance, geo_scale, keep_space)
    audit_result <- .coverage_metrics(raw$nearest, tolerance)
  }
  passed <- exact || audit_result[["coverage"]] >= control$coverage
  if (!passed) {
    warning(sprintf(paste0("Order %d: the independent audit of the final %s-group sample covered ",
                           "%.2f%% of reference groups, below the %.0f%% target. The mean budget ",
                           "was not increased."),
                    k, format(budget, big.mark = ","), 100 * audit_result[["coverage"]],
                    100 * control$coverage), call. = FALSE)
  }
  regression <- if (transformed) {
    if (isTRUE(getOption("multisite.coverage.progress"))) {
      message(sprintf("Order %d, auditing the transformed design in batches", k))
    }
    design_env <- raw_environment[, scaling$retained, drop = FALSE]
    fresh <- .coverage_regression(design_env, sets, audit, distance, tolerance, position, spread_only)
    list(pilot = NULL, fresh = fresh)
  }
  participation <- tabulate(sets, nbins = N)
  list(sets = sets, weights = rep(1, nrow(sets)), fresh_sets = sets,
       fresh_weights = rep(1, nrow(sets)), order = k, n_sets = nrow(sets),
       total_combinations = total, coverage = audit_result[["coverage"]],
       audit_coverage = audit_result[["coverage"]], audit = audit_result,
       fresh_audit = audit_result, audit_passed = passed,
       site_coverage = mean(participation > 0), participation = participation,
       fresh_participation = participation, history = history, exact = exact,
       converged = passed, termination = if (exact) "complete_enumeration" else "mean_budget",
       regression = regression,
       space = raw$space,
       audit_space = if (keep_space) .coverage_thin(audit_space))
}

# Monte Carlo mean accumulation curve in the single-path history layout.
.coverage_mean_history <- function(history, k) {
  h <- history[history$order == k, , drop = FALSE]
  if (!nrow(h)) return(NULL)
  metrics <- c("coverage", "mean_distance", "median_distance", "q95_distance", "max_distance",
               "site_coverage", "min_participation", "median_participation", "max_participation")
  out <- stats::aggregate(h[metrics], h["n_sets"], mean)
  data.frame(order = k, out[c("n_sets", metrics)], improvement = NA_real_, row.names = NULL)
}
