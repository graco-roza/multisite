test_that("the default is 30 and final budgets average the stopping budgets", {
  expect_identical(formals(msgdum_sampling)$repeats, 30L)
  draw <- function(repeats, seed = 12L) suppressWarnings(msgdum_sampling(
    cbind(pH = sqrt(1:24), nitrogen = sin(1:24)), order = c(2L, 3L),
    min_sets = 12, max_sets = 49, reference_sets = 35, audit_sets = 27,
    transformed = FALSE, repeats = repeats, cores = 1, seed = seed
  ))
  once <- draw(1L)
  repeated <- draw(30L)
  expect_null(once$uncertainty)
  expect_identical(repeated$uncertainty$repeats, 30L)
  expect_equal(.coverage_final_budget(c(10, 11, 12, 12), 40, 30), 12)
  expect_equal(.coverage_final_budget(c(10, 11, 12, 12), 40, 11), 11)
  expect_equal(vapply(repeated$results, function(z) nrow(z$fresh_sets), integer(1)),
               stats::setNames(repeated$uncertainty$selection_summary$mean_budget, c("2", "3")))
  expect_identical(repeated, draw(30L))
  expect_true(all(c("median_budget", "cap_rate", "audit_failure_rate") %in% names(summary(repeated))))

  set.seed(147)
  initial_seed <- .Random.seed
  invisible(draw(3L))
  expect_identical(.Random.seed, initial_seed)
})

test_that("coverage and distance curves use common nested budgets", {
  out <- suppressWarnings(msgdum_sampling(cbind(pH = 1:15, nitrogen = sin(1:15)), order = 3,
    min_sets = 10, max_sets = 43, reference_sets = 90, audit_sets = 48,
    tolerance = 0.1, repeats = 4, cores = 1, transformed = FALSE, seed = 71))
  h <- out$uncertainty$history
  for (r in split(h, h$replicate)) {
    expect_equal(r$n_sets, c(10, 20, 40, 43))
    expect_true(all(diff(r$coverage) >= 0))
    expect_true(all(diff(r$site_coverage) >= 0))
    expect_true(all(diff(r$min_participation) >= 0))
    expect_true(all(diff(r$q95_distance) <= 0))
    expect_true(all(diff(r$max_distance) <= 0))
  }
  expect_true(all(h$audit_lower <= h$coverage & h$coverage <= h$audit_upper))
  s <- out$uncertainty$summary
  expect_true(all(s$lower <= s$median & s$median <= s$upper))
  expect_equal(s$mcse, s$sd / sqrt(s$repeats))
  p <- h$coverage[h$n_sets == 20]
  q <- subset(s, n_sets == 20 & metric == "coverage")
  expect_equal(c(q$lower, q$upper), unname(quantile(p, c(.025, .975))))
  expect_equal(h$audit_mcse, sqrt(h$coverage * (1 - h$coverage) / 48))
  expect_gt(.coverage_wilson(0, 48, .95, FALSE)[["audit_upper"]], 0)
  expect_lt(.coverage_wilson(1, 48, .95, FALSE)[["audit_lower"]], 1)
})

test_that("exact pairwise policy includes intermediate and exact points", {
  e <- cbind(pH = 1:6)
  x <- msgdum_sampling(e, order = 2, min_sets = 20, max_sets = 50,
    reference_sets = 20, repeats = 3, cores = 1, transformed = FALSE, seed = 59)
  h <- x$uncertainty$history
  expect_equal(sort(unique(h$n_sets)), c(7, 15))
  expect_equal(h$min_participation[h$n_sets == 15], rep(5, 3))
  expect_true(all(h$coverage[h$n_sets == 15] == 1))
  expect_true(all(h$q95_distance[h$n_sets == 15] == 0))
  expect_true(all(x$uncertainty$summary$sd[x$uncertainty$summary$n_sets == 15] == 0))
  expect_true(all(h$audit_lower[h$n_sets == 15] == 1))
  expect_true(all(x$uncertainty$selection$termination == "complete_enumeration"))
  expect_true(all(x$uncertainty$selection$selected_budget == 15))

  custom <- msgdum_sampling(e, order = 2, min_sets = 3, max_sets = 15,
    uncertainty_budgets = c(2, 4), reference_sets = 20,
    repeats = 2, cores = 1, transformed = FALSE, seed = 59)
  expect_equal(sort(unique(custom$uncertainty$history$n_sets)), c(2, 4, 15))
  expect_true(all(custom$uncertainty$selection$selected_budget == 15))
})

test_that("custom reporting budgets cannot advance adaptive stopping", {
  testthat::local_mocked_bindings(.package = "multisite",
    .coverage_nearest = function(sampled, reference) rep(0, nrow(reference)))
  e <- cbind(pH = 1:20)
  f <- function(budgets) msgdum_sampling(e, 3, min_sets = 8, max_sets = 64,
    site_coverage = .01, patience = 2, reference_sets = 10, repeats = 3,
    uncertainty_budgets = budgets, cores = 1, transformed = FALSE, seed = 4)
  adaptive <- f(NULL)
  custom <- f(c(24, 2, 1, 10, 2, 100))
  expect_identical(adaptive$uncertainty$selection, custom$uncertainty$selection)
  expect_true(all(custom$uncertainty$selection$selected_budget == 32))
  expect_equal(sort(unique(custom$uncertainty$history$n_sets)), c(1, 2, 10, 24, 64))
  expect_error(f(0), "positive integer")
})

test_that("capping and failed independent audits are reported separately", {
  testthat::local_mocked_bindings(.package = "multisite",
    .coverage_nearest = function(sampled, reference) rep(if (nrow(reference) == 23) 1 else 0,
                                                       nrow(reference)))
  f <- function(reference_sets, audit_sets) msgdum_sampling(cbind(pH = 1:20), 3,
    min_sets = 10, max_sets = 80, site_coverage = .01, patience = 1, repeats = 3,
    reference_sets = reference_sets, audit_sets = audit_sets,
    transformed = FALSE, cores = 1, seed = 7)
  ok <- f(15, 25)$uncertainty
  failed <- suppressWarnings(f(15, 23))$uncertainty
  capped <- f(23, 25)$uncertainty
  expect_identical(ok$history$reference_coverage, failed$history$reference_coverage)
  expect_identical(ok$selection$selected_budget, failed$selection$selected_budget)
  expect_true(all(failed$selection$termination == "audit_coverage_failed"))
  expect_true(all(failed$selection$selected_budget == 20))
  expect_equal(failed$selection_summary$audit_failure_rate, 1)
  expect_true(all(capped$selection$termination == "maximum_budget"))
  expect_true(all(capped$selection$selected_budget == 80))
  expect_equal(capped$selection_summary$cap_rate, 1)
})

test_that("one independent common audit and separate reference streams are used", {
  original <- coverage_reference_cpp
  record <- new.env()
  record$seeds <- list()
  record$sizes <- integer()
  testthat::local_mocked_bindings(.package = "multisite", coverage_reference_cpp = function(n, k, size) {
    record$sizes <- c(record$sizes, size)
    record$seeds <- c(record$seeds, list(.Random.seed))
    original(n, k, size)
  })
  control <- .coverage_controls(min_sets = 8, max_sets = 20, reference_sets = 11, audit_sets = 13)
  scale <- .coverage_scaling(cbind(pH = 1:20))
  set.seed(89)
  .coverage_uncertainty_order(scale, 3L, control, repeats = 3L, interval = .95, budgets = NULL)
  expect_equal(record$sizes, c(13, 11, 11, 11))
  expect_length(unique(record$seeds), 4L)
})

test_that("parallel repetitions agree with serial repetitions", {
  # PSOCK workers load the installed package rather than a pkgload namespace.
  if (!file.exists(system.file("Meta", "package.rds", package = "multisite"))) {
    skip("Parallel regression is verified against the installed package")
  }
  f <- function(cores) suppressWarnings(msgdum_sampling(cbind(pH = sqrt(1:25)), order = c(2, 3),
    min_sets = 8, max_sets = 45, reference_sets = 30, repeats = 4, cores = cores,
    transformed = FALSE, seed = 193))
  expect_identical(f(1L), f(2L))
})

test_that("unsupported replication controls are rejected and coverage uses a percent axis", {
  e <- cbind(pH = sqrt(1:15))
  expect_error(msgdum_sampling(e, strategy = "space_filling"), "requires strategy")
  expect_error(msgdum_sampling(e, interval = 1), "interval")
  expect_error(msgdum_sampling(e, repeats = 0), "repeats")
  expect_error(msgdum_sampling(e, cores = 0), "cores")
  expect_error(msgdum_sampling(e, uncertainty_budgets = -1), "positive integer")
  x <- suppressWarnings(msgdum_sampling(e, order = 3, min_sets = 8, max_sets = 40, reference_sets = 20,
    repeats = 4, cores = 1, transformed = FALSE, seed = 41))
  figure <- plot(x)
  expect_s3_class(figure, "patchwork")
  coverage <- ggplot2::ggplot_build(plot(x, type = "coverage"))
  audit <- coverage$data[[length(coverage$data)]]
  expect_equal(audit$y, unname(x$results[[1L]]$fresh_audit["coverage"]))
  expect_true(all(audit$shape == 23))
  expect_s3_class(plot(x, type = "diagnostics"), "patchwork")
  built <- ggplot2::ggplot_build(figure[[1L]])
  expect_match(built$layout$panel_scales_y[[1L]]$labels(.95), "%")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_warning(patchwork::patchworkGrob(figure))
})

test_that("the final mean budget is drawn and audited independently without enlarging it", {
  original_reference <- coverage_reference_cpp
  original_draw <- coverage_draw_cpp
  record <- new.env()
  record$audit_seeds <- list()
  record$draws <- list()
  testthat::local_mocked_bindings(.package = "multisite",
    coverage_reference_cpp = function(n, k, size) {
      if (size == 19L) record$audit_seeds <- c(record$audit_seeds, list(.Random.seed))
      original_reference(n, k, size)
    },
    coverage_draw_cpp = function(state, size) {
      result <- original_draw(state, size)
      record$draws <- c(record$draws, list(result))
      result
    },
    .coverage_nearest = function(sampled, reference) rep(if (nrow(reference) == 19L) 1 else 0,
                                                       nrow(reference)))
  expect_warning(design <- msgdum_sampling(cbind(pH = 1:20), order = 3, min_sets = 10,
    max_sets = 80, site_coverage = .01, patience = 1, repeats = 3, reference_sets = 15,
    audit_sets = 19L, transformed = FALSE, cores = 1, seed = 7), "mean budget was not increased")
  final <- design$results[["3"]]
  expect_identical(final$fresh_sets, record$draws[[length(record$draws)]])
  expect_length(unique(record$audit_seeds), 2)
  expect_false(final$audit_passed)
  expect_equal(final$n_sets, 20)
})

test_that("bounded batches preserve seeded draws, stopping and exact audit results", {
  e <- cbind(pH = sqrt(1:24), nitrogen = sin(1:24))
  run <- function() suppressWarnings(msgdum_sampling(e, order = 3, min_sets = 9,
    max_sets = 75, reference_sets = 36, audit_sets = 29, repeats = 3L,
    cores = 1L, transformed = FALSE, seed = 193L))
  whole <- run()
  testthat::local_mocked_bindings(.package = "multisite",
    .coverage_batch_rows = function(environment, k, distance) 5L)
  expect_identical(run(), whole)
})

test_that("rank table compaction preserves a uniform stream across batch sizes", {
  n <- 105L
  k <- 3L
  total <- as.integer(choose(n, k))
  draw <- function(sizes) withr::with_seed(193L, {
    sampler <- coverage_sampler_cpp(n, k, lchoose(n, k))
    do.call(rbind, lapply(sizes, function(size) coverage_draw_cpp(sampler, size)))
  })
  one <- draw(total)
  expect_identical(draw(c(rep(15000L, 10L), total - 150000L)), one)
  expect_equal(anyDuplicated(one, MARGIN = 1L), 0L)
})

test_that("rotated exact searches preserve distances and coverage membership", {
  withr::local_seed(32L)
  x <- matrix(stats::rnorm(8500 * 20), ncol = 20)
  x <- x + x[, 1L] %o% seq_len(ncol(x))
  query <- rbind(x[1:12, ], x[13:40, ] + .25)
  baseline <- .coverage_nearest(x, query, NULL)
  rotated <- .coverage_search_space(x)
  expect_false(is.null(rotated))
  expect_equal(.coverage_nearest(x, query, rotated), baseline, tolerance = 1e-12)
  expect_identical(.coverage_inside(x, query, rotated, .25 + 1e-8), baseline <= .25 + 1e-8)
  for (tol in c(.1, .3)) {
    expect_identical(.coverage_inside(x, query, rotated, tol), baseline <= tol)
  }
})

test_that("uncapped coverage can stop early or exhaust a finite population", {
  env <- cbind(gradient = seq_len(10L))
  exhaustive <- function(repeats) suppressWarnings(msgdum_sampling(
    env, order = 3L, coverage = 1, tolerance = 1e-8, min_sets = 5L,
    reference_sets = 40L, transformed = FALSE, repeats = repeats, cores = 1L, seed = 51))
  for (repeats in c(1L, 3L)) {
    z <- exhaustive(repeats)$results[["3"]]
    expect_true(z$exact)
    expect_equal(z$n_sets, choose(10L, 3L))
    expect_equal(z$fresh_audit[["coverage"]], 1)
    expect_identical(z$termination, "complete_enumeration")
  }
  large <- msgdum_sampling(matrix(1, 80L, 1L), order = 30L, min_sets = 100L,
    reference_sets = 25L, transformed = FALSE, repeats = 2L, cores = 1L, seed = 20)
  expect_gt(large$results[["30"]]$total_combinations, .Machine$integer.max)
  expect_true(large$results[["30"]]$converged)
  expect_false(large$results[["30"]]$exact)
})
