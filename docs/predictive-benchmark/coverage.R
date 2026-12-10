# The native combination matrix uses R integer indexing. There is no
# experiment-level budget cap. A failure at the representational limit is
# recorded as a failure rather than a 95% result.
native_limit <- function(order) .Machine$integer.max %/% order

get_sampling <- function(env, xy, k, seed, cores = 1L, repeats = 30L) {
  multisite::msgdum_sampling(env, order = k, coordinates = xy, lonlat = !is.null(xy),
    geographic = !is.null(xy), coverage = .95, min_sets = 3000L, max_sets = native_limit(k),
    reference_sets = 10000L, audit_sets = 20000L, repeats = repeats, cores = cores,
    transformed = FALSE, seed = seed)
}

# Pairwise enumeration has a known budget and coverage in every replicate.
# Skip redundant nearest-neighbour searches for synthetic intermediate budgets.
exact_pair_record <- function(n, repeats = 30L) {
  count <- choose(n, 2)
  selection <- data.frame(order = 2L, replicate = seq_len(repeats), selected_budget = count,
                          termination = "complete_enumeration", converged = TRUE)
  h <- data.frame(order = 2L, n_sets = count, coverage = 1, site_coverage = 1,
    min_participation = n - 1L, median_participation = n - 1L, q95_distance = 0,
    max_distance = 0, replicate = seq_len(repeats))
  list(summary = data.frame(order = 2L, combinations = count, possible = count,
    coverage = 1, audit_coverage = 1, fresh_audit = 1, site_coverage = 1,
    converged = TRUE, exact = TRUE, termination = "complete_enumeration",
    multisite:::.coverage_budget_summary(selection)[-1L]), history = h, selection = selection,
    accumulation = multisite:::.coverage_mc_summary(h),
    audit = multisite:::.coverage_metrics(0, .25), budget_source = "exact_pairs")
}

sampling_record <- function(design) {
  result <- design$results[[1L]]
  list(summary = as.data.frame(summary(design)), history = design$uncertainty$history,
    selection = design$uncertainty$selection, accumulation = design$uncertainty$summary,
    audit = result$fresh_audit, budget_source = "adaptive")
}

random_groups <- function(n, k, size, seed) {
  total <- round(choose(n, k))
  withr::with_seed(seed, {
    if (total <= size) {
      multisite:::coverage_enumerate_cpp(n, k, total)
    } else {
      multisite:::coverage_draw_cpp(multisite:::coverage_sampler_cpp(n, k, lchoose(n, k)), size)
    }
  })
}


# Audit a new uniform draw admitted by a fixed pilot budget. This uses the
# native coverage geometry and exactly the same distance tolerance as the
# adaptive searches, with an independent with-replacement reference.
audit_pilot_budget <- function(env, xy, k, seed, pilot) {
  n <- nrow(env)
  total <- round(choose(n, k))
  budget <- min(total, pilot$summary$combinations)
  seeds <- withr::with_seed(seed, sample.int(.Machine$integer.max, 2L))
  sets <- random_groups(n, k, budget, seeds[1L])
  participation <- tabulate(sets, nbins = n)
  exact <- budget == total
  metrics <- if (exact) {
    multisite:::.coverage_metrics(0, .25)
  } else {
    audit <- withr::with_seed(seeds[2L], multisite:::coverage_reference_cpp(n, k, 20000L))
    scaled <- multisite:::.coverage_scaling(env, allow_constant = TRUE)$environment
    distance <- if (!is.null(xy)) multisite::coords_dist(as.matrix(xy), lonlat = TRUE)
    geo_scale <- if (!is.null(distance)) {
      pairs <- stats::as.dist(distance)
      spread <- stats::sd(pairs)
      c(mean(pairs), if (is.finite(spread) && spread > 0) spread else 1)
    }
    sample_space <- multisite:::.coverage_space(scaled, sets, distance, geo_scale)
    audit_space <- multisite:::.coverage_space(scaled, audit, distance, geo_scale)
    multisite:::.coverage_metrics(multisite:::.coverage_nearest(sample_space, audit_space), .25)
  }
  coverage <- unname(metrics[["coverage"]])
  if (coverage < .95 || any(participation == 0L)) {
    return(list(rejected_audit = coverage, rejected_site_coverage = mean(participation > 0)))
  }

  # A single audit describes a fixed draw. It contributes no extra adaptive
  # repetitions, selected-budget interval or fabricated accumulation curve.
  summary <- pilot$summary
  for (field in names(summary)) summary[[field]][1L] <- NA
  summary$order <- k
  summary$combinations <- nrow(sets)
  summary$possible <- total
  summary$coverage <- summary$audit_coverage <- summary$fresh_audit <- coverage
  summary$site_coverage <- mean(participation > 0)
  summary$exact <- exact
  summary$termination <- "audited_pilot_reuse"
  summary$repeats <- 0L
  sampling <- list(summary = summary, history = NULL, accumulation = NULL,
                   selection = NULL, audit = metrics, budget_source = "pilot_reuse",
                   pilot_split = pilot$split, pilot_budget = pilot$summary$combinations)
  list(sets = sets, sampling = sampling)
}
