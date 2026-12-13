test_that("exact and nested geometric coverage agree with direct RMS distances", {
  x <- cbind(position = c(-1, 0, 1), spread = c(0, 1, 2))
  expect_equal(.joint_coverage_reference(x, x), 1)
  withr::local_seed(123)
  ref <- matrix(rnorm(200), ncol = 2)
  samp <- matrix(rnorm(400), ncol = 2)
  budgets <- c(10, 20, 50, 100, 200)
  direct <- vapply(budgets, function(m) {
    .joint_coverage_reference(samp[seq_len(m), , drop = FALSE], ref)
  }, numeric(1L))
  hits <- rep(FALSE, nrow(ref))
  streaming <- vapply(seq_along(budgets), function(j) {
    start <- if (j == 1L) 1L else budgets[j - 1L] + 1L
    hits <<- .coverage_binary_update(ref, samp[start:budgets[j], , drop = FALSE], hits, .25)
    mean(hits)
  }, numeric(1L))
  expect_true(all(diff(streaming) >= 0))
  expect_equal(streaming, direct)
})

test_that("reversed associations have matching marginals and distinct joint composition", {
  ref <- cbind(environment = c(-1, 1), response = c(-1, 1))
  samp <- cbind(environment = c(-1, 1), response = c(1, -1))
  expect_equal(.joint_coverage_reference(samp[, 1, drop = FALSE], ref[, 1, drop = FALSE]), 1)
  expect_equal(.joint_coverage_reference(samp[, 2, drop = FALSE], ref[, 2, drop = FALSE]), 1)
  expect_equal(.joint_coverage_reference(samp, ref), 0)
  expect_gt(unname(.joint_projected_distance(samp, c(1, 1), ref, .joint_directions(1L))["maximum"]), .1)
})

test_that("incremental weighted CDFs retain exact distances at jumps and between knots", {
  expect_equal(.joint_cdf_distance(c(0, 1), c(3, 1), c(0, 0, 0, 1)), 0)
  expect_equal(.joint_cdf_distance(c(0, 1), c(1, 1), c(0, 0, 0, 1)), .25)
  withr::local_seed(32)
  for (ref in list(c(0, 0, 0, 1), sort(rnorm(50)), rep(1, 30))) {
    x <- c(rnorm(100), sample(ref, 30, replace = TRUE))
    w <- rexp(length(x))
    target <- .joint_cdf_target(ref)
    counts <- list(before = numeric(length(target$grid) + 1L),
                   through = numeric(length(target$grid) + 1L))
    for (i in split(seq_along(x), ceiling(seq_along(x) / 17L))) {
      counts <- .joint_cdf_add(x[i], w[i], target, counts)
    }
    delta <- max(abs(cumsum(head(counts$before, -1)) / sum(w) - target$before),
                 abs(cumsum(head(counts$through, -1)) / sum(w) - target$through))
    expect_equal(delta, .joint_cdf_distance(x, w, ref), tolerance = 1e-12)
  }
  expect_equal(.joint_ess(rep(1, 100)), 100)
  expect_lt(.joint_ess(c(100, rep(1, 99))), 100)
})

test_that("duplicating environmental axes keeps the intended block weighting", {
  env <- matrix(c(-1, 1), ncol = 1L)
  response <- matrix(c(-.1, .6), ncol = 1L)
  initial <- as.numeric(dist(.joint_embedding(env, response)))
  duplicated <- as.numeric(dist(.joint_embedding(cbind(env, env), response)))
  expect_equal(initial, sqrt((2^2 + .7^2) / 2))
  expect_equal(duplicated, initial)
  expect_equal(as.numeric(dist(.joint_embedding(env, response[, FALSE, drop = FALSE]))), 2)
})

joint_fixture <- function() {
  sites <- 12L
  list(community = cbind(primary = 1:sites, common = rep(1, sites),
                         uncommon = rep(c(0, 1), sites / 2)),
       environment = data.frame(pH = sqrt(seq_len(sites))),
       strata = rep(1:3, each = 4L))
}

test_that("constant response reduces joint distance to environmental distance without fitting", {
  x <- joint_fixture()
  x$community <- cbind(x$community[, 1L], x$community[, 1L])
  local_mocked_bindings(.msgdum_fit = function(...) stop("unexpected fit"),
                        msgdum = function(...) stop("unexpected model"),
                        msgdum_bootstrap = function(...) stop("unexpected bootstrap"))
  d <- msgdum_sampling(x$environment, community = x$community, strategy = "uniform",
                       min_sets = 12L, max_sets = 60L, reference_sets = 80L,
                       audit_sets = 80L, repeats = 2L, cores = 1L, seed = 12)
  expect_true(d$reference_diagnostics$constant_response)
  expect_true(all(d$history$response_coverage == 1))
  expect_equal(d$history$joint_coverage, d$history$environmental_coverage)
  expect_true(all(is.finite(d$history$projected_distance)))
  both <- x
  both$environment$pH <- 1
  constant <- msgdum_sampling(both$environment, community = both$community, strategy = "uniform",
                              min_sets = 12, max_sets = 60, reference_sets = 80,
                              repeats = 1, seed = 9)
  expect_true(constant$reference_diagnostics$constant_environment)
  expect_true(all(constant$history$joint_coverage == 1))
  expect_s3_class(plot(d), "ggplot")
  expect_s3_class(plot(d, type = "budget"), "ggplot")
})

test_that("diagnostic samples and weights use the modelling sampler", {
  x <- joint_fixture()
  for (strategy in c("uniform", "species", "environmental")) {
    actual <- withr::with_seed(123, .joint_sample(x, 3L, strategy, 50L))
    sampling <- if (strategy == "uniform") "random" else strategy
    expected <- withr::with_seed(123, .msgdum_sets(x$community, 3L, sampling, 50L, x$strata))
    expect_identical(actual, expected)
  }
  sample <- withr::with_seed(123, .joint_sample(x, 2L, "species", 10000L))
  exact <- t(combn(nrow(x$community), 2L))
  # A nonconstant species is present in both sites of a combination.
  candidate <- rowSums(matrix(x$community[, "uncommon"][sample$idx], ncol = 2L)) == 2L
  population <- rowSums(matrix(x$community[, "uncommon"][exact], ncol = 2L)) == 2L
  expect_lt(abs(weighted.mean(candidate, sample$weights) - mean(population)), .02)
  expect_lt(abs(weighted.mean(candidate, sample$weights) - mean(population)),
            abs(mean(candidate) - mean(population)))
})

test_that("independent audit streams do not select a pilot budget", {
  x <- joint_fixture()
  d <- function() msgdum_sampling(x$environment, community = x$community, order = 3,
    strategy = "uniform", min_sets = 24, max_sets = 96, reference_sets = 50,
    audit_sets = 50, distribution_tolerance = .8, repeats = 3, cores = 1, seed = 123)
  a <- d()
  original <- .joint_reference
  local_mocked_bindings(.joint_reference = function(inputs, order, settings, seeds) {
    seeds[2L] <- seeds[2L] + 1
    original(inputs, order, settings, seeds)
  })
  b <- d()
  expect_identical(a$history, b$history)
  expect_identical(a$repetitions, b$repetitions)
  expect_false(identical(a$reference_diagnostics, b$reference_diagnostics))
})

test_that("environment-only calls preserve the existing return value", {
  e <- joint_fixture()$environment
  run <- function(...) msgdum_sampling(e, min_sets = 10, max_sets = 14, repeats = 1, seed = 12, ...)
  expect_s3_class(run(community = NULL), "multisite_sampling")
  expect_identical(run(community = NULL), run())
})

test_that("caps, audits, reference precision and passing fractions are explicit", {
  x <- joint_fixture()
  run <- function(...) msgdum_sampling(x$environment, community = x$community, order = 3,
    strategy = "uniform", min_sets = 2, max_sets = 2, reference_sets = 250,
    audit_sets = 250, repeats = 3, cores = 1, seed = 19, ...)
  cap <- run()
  expect_identical(cap$summary$termination, "maximum_budget")
  expect_true(is.na(cap$summary$recommended_sets))
  original <- .joint_reference
  local_mocked_bindings(.joint_reference = function(...) {
    r <- original(...)
    r$diagnostics$sufficient_precision <- FALSE
    r
  })
  insufficient <- run()
  expect_identical(insufficient$summary$termination, "insufficient_reference_precision")
  expect_equal(nrow(insufficient$history), 0)
})

test_that("audit failure retains an estimate and too few passing paths prevents ranking", {
  x <- joint_fixture()
  run <- function() msgdum_sampling(x$environment, community = x$community, order = 3,
    strategy = "uniform", min_sets = 24, max_sets = 96, reference_sets = 250,
    audit_sets = 250, repeats = 3, cores = 1, seed = 19)
  template <- run()$history[1L, ]
  template <- template[, setdiff(names(template), c("order", "strategy", "replicate"))]
  local_mocked_bindings(.joint_worker = function(...) list(history = template, termination = "passed"),
    .joint_run = function(...) list(history = template, termination = "audit_failed"))
  failed_audit <- run()
  expect_false(failed_audit$summary$audit_passed)
  expect_false(failed_audit$summary$best_verified)
  expect_true(is.finite(failed_audit$summary$recommended_sets))
  local_mocked_bindings(.joint_worker = function(r, ...) {
    list(history = template, termination = if (r == 1L) "passed" else "maximum_budget")
  })
  failed_paths <- run()
  expect_equal(failed_paths$summary$passing_fraction, 1 / 3)
  expect_false(failed_paths$summary$best_verified)
  expect_true(is.na(failed_paths$summary$recommended_sets))
})

test_that("a cheaper enumeration is reported as a shared alternative", {
  x <- joint_fixture()
  d <- msgdum_sampling(x$environment, community = x$community, order = 2,
    min_sets = 66, reference_sets = 100, repeats = 2, cores = 1, seed = 12)
  exact <- d$summary[d$summary$strategy == "exact", ]
  expect_equal(exact$recommended_sets, 66)
  expect_true(exact$best_verified)
  expect_true(all(d$summary$termination[d$summary$strategy != "exact"] == "exact_alternative"))
})

test_that("very small independent references can fail the precision preflight", {
  x <- joint_fixture()
  d <- msgdum_sampling(x$environment, community = x$community, order = 3,
    strategy = "species", min_sets = 5, max_sets = 10, reference_sets = 3,
    audit_sets = 3, distribution_tolerance = 1e-8, repeats = 2, cores = 1, seed = 12)
  expect_false(d$reference_diagnostics$sufficient_precision)
  expect_identical(d$summary$termination, "insufficient_reference_precision")
  expect_equal(nrow(d$audit), 0L)
})
