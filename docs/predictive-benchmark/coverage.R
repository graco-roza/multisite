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
    audit = multisite:::.coverage_metrics(0, .25))
}

sampling_record <- function(design) {
  result <- design$results[[1L]]
  list(summary = as.data.frame(summary(design)), history = design$uncertainty$history,
    selection = design$uncertainty$selection, accumulation = design$uncertainty$summary,
    audit = result$fresh_audit)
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
