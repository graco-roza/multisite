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

.coverage_uncertainty_repeat <- function(r, seeds, environment, k, total, control, grid, reporting,
    checkpoints, force_exact, audit_space, distance, geo_scale, interval) {
  n <- nrow(environment)
  withr::with_seed(seeds[r, "sample"], {
    exact_only <- min(grid) == total
    if (!exact_only) {
      reference <- withr::with_seed(seeds[r, "reference"],
        coverage_reference_cpp(n, k, control$reference_sets))
      reference_space <- .coverage_space(environment, reference, distance, geo_scale)
      rm(reference)
      sampler <- coverage_sampler_cpp(n, k, lchoose(n, k))
      audit_best <- rep(Inf, nrow(audit_space))
      reference_best <- rep(Inf, nrow(reference_space))
    }
    participation <- integer(n)
    previous_budget <- 0
    previous_coverage <- NA_real_
    stable <- 0L
    selected <- if (force_exact) total else NA_real_
    termination <- if (force_exact) "complete_enumeration" else "maximum_budget"
    history <- vector("list", length(reporting))
    line <- 0L
    for (budget in grid) {
      exact <- budget == total
      improvement <- NA_real_
      if (exact) {
        audit_best <- 0
        reference_coverage <- 1
        participation[] <- round(choose(n - 1L, k - 1L))
      } else {
        new <- coverage_draw_cpp(sampler, budget - previous_budget)
        sampled <- .coverage_space(environment, new, distance, geo_scale)
        participation <- participation + tabulate(new, nbins = n)
        audit_best <- pmin(audit_best, .coverage_nearest(sampled, audit_space))
        reference_best <- pmin(reference_best, .coverage_nearest(sampled, reference_space))
        reference_coverage <- mean(reference_best <= control$tolerance)
      }
      if (budget %in% checkpoints) {
        improvement <- reference_coverage - previous_coverage
        stable <- if (!is.na(improvement) && abs(improvement) <= control$stability)
          stable + 1L else 0L
        previous_coverage <- reference_coverage
        if (is.na(selected)) {
          if (exact) {
            selected <- budget
            termination <- "complete_enumeration"
          } else if (reference_coverage >= control$coverage &&
                     mean(participation > 0) >= control$site_coverage && stable >= control$patience) {
            selected <- budget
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
      if (!is.na(selected) && budget >= reporting[length(reporting)]) break
    }
    if (is.na(selected)) selected <- max(checkpoints)
    list(history = do.call(rbind, history), selection = data.frame(
      order = k, replicate = r, selected_budget = selected, termination = termination,
      converged = termination %in% c("coverage_convergence", "complete_enumeration")))
  })
}

.coverage_uncertainty_order <- function(scaling, k, control, repeats, interval, budgets,
    distance = NULL, geo_scale = NULL, cluster = NULL) {
  x <- scaling$environment
  n <- nrow(x)
  total <- round(choose(n, k))
  checkpoints <- .coverage_budget_grid(control$min_sets, control$max_sets, total, control$growth)
  reporting <- if (is.null(budgets)) checkpoints else
    .coverage_budget_grid(control$min_sets, control$max_sets, total, control$growth, budgets)
  force_exact <- total <= control$min_sets ||
    (control$exact_pairwise && k == 2L && total <= control$max_sets)
  if (k == 2L && total <= control$max_sets) {
    if (is.null(budgets) && length(reporting) == 1L && total > 1) {
      reporting <- c(max(1, floor(total / control$growth)), reporting)
    }
    reporting <- sort(unique(c(reporting, total)))
  }
  if (force_exact) reporting <- sort(unique(c(reporting, total)))
  grid <- sort(unique(c(checkpoints, reporting)))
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
    function(...) parallel::parLapply(cluster, ...)
  out <- apply_repeats(seq_len(repeats), .coverage_uncertainty_repeat,
    seeds = repetition_seeds, environment = x, k = k, total = total, control = control, grid = grid,
    reporting = reporting, checkpoints = checkpoints, force_exact = force_exact,
    audit_space = audit_space, distance = distance, geo_scale = geo_scale, interval = interval)
  list(history = do.call(rbind, lapply(out, "[[", "history")),
       selection = do.call(rbind, lapply(out, "[[", "selection")))
}

.coverage_uncertainty <- function(scaling, orders, controls, repeats, interval, budgets,
                                  distance, geo_scale, cores) {
  cluster <- NULL
  if (cores > 1L) {
    cluster <- withr::with_preserve_seed(parallel::makePSOCKcluster(min(cores, repeats)))
    on.exit(parallel::stopCluster(cluster), add = TRUE)
    parallel::clusterCall(cluster, function(paths, rng) {
      .libPaths(paths)
      do.call(RNGkind, as.list(rng))
      NULL
    }, .libPaths(), RNGkind())
  }
  out <- Map(function(k, control) .coverage_uncertainty_order(scaling, k, control,
    repeats, interval, budgets, distance, geo_scale, cluster), orders, controls)
  history <- do.call(rbind, lapply(out, "[[", "history"))
  selection <- do.call(rbind, lapply(out, "[[", "selection"))
  list(history = history, summary = .coverage_uncertainty_summary(history, interval),
       selection = selection, selection_summary = .coverage_selection_summary(selection, interval),
       interval = interval, repeats = repeats, reference_type = "common_independent_audit")
}

.coverage_uncertainty_summary <- function(history, interval) {
  alpha <- (1 - interval) / 2
  metrics <- c("coverage", "site_coverage", "min_participation", "median_participation",
               "q95_distance", "max_distance")
  groups <- split(history, list(history$order, history$n_sets), drop = TRUE)
  out <- do.call(rbind, lapply(groups, function(d) {
    do.call(rbind, lapply(metrics, function(metric) {
      values <- d[[metric]]
      limits <- stats::quantile(values, c(alpha, 1 - alpha), names = FALSE)
      sd <- stats::sd(values)
      data.frame(order = d$order[1L], n_sets = d$n_sets[1L], metric = metric,
        mean = mean(values), median = stats::median(values), sd = sd,
        lower = limits[1L], upper = limits[2L], mcse = sd / sqrt(length(values)),
        repeats = length(values))
    }))
  }))
  out <- out[order(out$order, out$metric, out$n_sets), ]
  rownames(out) <- NULL
  out
}

.coverage_selection_summary <- function(selection, interval) {
  alpha <- (1 - interval) / 2
  groups <- split(selection, selection$order)
  do.call(rbind, lapply(unname(groups), function(d) {
    limits <- stats::quantile(d$selected_budget, c(alpha, 1 - alpha), names = FALSE)
    data.frame(order = d$order[1L], median_budget = stats::median(d$selected_budget),
      lower_budget = limits[1L], upper_budget = limits[2L],
      min_budget = min(d$selected_budget), max_budget = max(d$selected_budget),
      convergence_rate = mean(d$converged), cap_rate = mean(d$termination == "maximum_budget"),
      audit_failure_rate = mean(d$termination == "audit_coverage_failed"), repeats = nrow(d))
  }))
}
