msgdum_sampling_primary <- function(...) msgdum_sampling(..., repeats = 1L)

test_that("coverage coordinates and complete enumeration match direct calculations", {
  x <- cbind(a = c(2, 4, 8, 11, 12, 19), constant = 1)
  sets <- t(combn(nrow(x), 3L))
  z <- as.numeric(scale(x[, 1L]))
  observed <- .coverage_space(.coverage_scaling(x)$environment, sets)
  expect_equal(observed[, "a_position"], apply(sets, 1, function(i) mean(z[i])))
  expect_equal(observed[, "a_spread"], apply(sets, 1, function(i) mean(dist(z[i]))))

  out <- msgdum_sampling_primary(x, order = c(2, 3), min_sets = 30, max_sets = 50, seed = 12)
  d <- out$results[["3"]]
  expect_identical(d$sets, sets)
  expect_identical(d$fresh_sets, sets)
  expect_equal(d$coverage, 1)
  expect_equal(d$audit_coverage, 1)
  expect_identical(d$termination, "complete_enumeration")
  expect_equal(d$participation, rep(choose(5, 2), 6))
  expect_identical(out$environmental_scaling$retained, c(a = TRUE, constant = FALSE))
  expect_equal(summary(out)$design_rank, vapply(out$results, function(a) a$regression$fresh$rank, integer(1)),
               ignore_attr = TRUE)
})

test_that("combination streams prevent duplicates across batches and exhaust small ranks", {
  for (order in c(2L, 3L, 5L, 6L)) {
    n <- 6L
    stream <- coverage_sampler_cpp(n, order, lchoose(n, order))
    all <- rbind(coverage_draw_cpp(stream, 4L), coverage_draw_cpp(stream, 100L))
    expect_equal(nrow(all), choose(n, order))
    expect_equal(anyDuplicated(all, MARGIN = 1L), 0L)
    expect_equal(nrow(coverage_draw_cpp(stream, 2L)), 0L)
    expect_equal(all[do.call(base::order, as.data.frame(all)), , drop = FALSE],
                 t(combn(n, order)))
  }
  stream <- coverage_sampler_cpp(1077L, 8L, lchoose(1077, 8))
  a <- rbind(coverage_draw_cpp(stream, 100L), coverage_draw_cpp(stream, 100L))
  expect_equal(anyDuplicated(a, MARGIN = 1L), 0L)
  expect_true(all(apply(a, 1L, function(i) all(diff(i) > 0))))
})

test_that("coverage histories are monotone and audit size cannot influence stopping", {
  e <- cbind(pH = sqrt(1:30), salinity = sin(1:30))
  sampler <- function(audit_sets, strategy = "uniform") msgdum_sampling_primary(e, 3,
    min_sets = 16, max_sets = 89, reference_sets = 70, tolerance = 1e-8,
    audit_sets = audit_sets, seed = 21, strategy = strategy, transformed = FALSE)
  set.seed(99)
  state <- .Random.seed
  a <- sampler(30)$results[[1L]]
  b <- sampler(71)$results[[1L]]
  expect_identical(.Random.seed, state)
  expect_identical(a, sampler(30)$results[[1L]])
  expect_identical(a$sets, b$sets)
  expect_identical(a$fresh_sets, b$fresh_sets)
  expect_identical(a$history, b$history)
  expect_false(identical(a$sets, a$fresh_sets))
  expect_true(all(diff(a$history$coverage) >= 0))
  expect_true(all(diff(a$history$site_coverage) >= 0))
  expect_true(all(diff(a$history$q95_distance) <= 0))
  expect_identical(a$termination, "maximum_budget")
  expect_false(a$converged)
  expect_equal(a$n_sets, 89)
  expect_equal(unname(a$audit["coverage"]),
               mean(.coverage_nearest(a$space, a$audit_space) <= 1e-8))

  targeted <- sampler(71, "space_filling")$results[[1L]]
  expect_null(targeted$weights)
  expect_equal(anyDuplicated(targeted$sets, MARGIN = 1L), 0L)
  expect_true(all(diff(targeted$history$coverage) >= 0))
})

test_that("audit failure preserves the selected budget and is explicit", {
  testthat::local_mocked_bindings(.package = "multisite",
    .coverage_nearest = function(sampled, reference) rep(if (nrow(reference) == 23) 1 else 0,
                                                       nrow(reference)))
  e <- cbind(x = 1:15)
  out <- msgdum_sampling_primary(e, 3, min_sets = 10, max_sets = 100, reference_sets = 13,
    audit_sets = 23, site_coverage = .01, patience = 1, transformed = FALSE, seed = 41)
  d <- out$results[[1L]]
  expect_equal(d$n_sets, 20)
  expect_equal(d$coverage, 1)
  expect_equal(d$audit_coverage, 0)
  expect_identical(d$termination, "audit_coverage_failed")
})

test_that("invalid adaptive inputs are rejected and plotting methods are editable", {
  x <- cbind(a = seq_len(10), b = sin(seq_len(10)))
  expect_error(msgdum_sampling_primary(x * 0), "No variable")
  expect_error(msgdum_sampling_primary(x + Inf), "finite numeric")
  expect_error(msgdum_sampling_primary(x, order = 2.5), "single integer")
  expect_error(msgdum_sampling_primary(x, order = c(2, 2)), "distinct")
  expect_error(msgdum_sampling_primary(x, min_sets = 130, max_sets = 100), "max_sets")
  expect_error(msgdum_sampling_primary(x, tolerance = 0), "tolerance")
  expect_error(msgdum_sampling_primary(x, site_coverage = 1.1), "site_coverage")
  expect_error(msgdum_sampling_primary(x, growth = 1), "growth")
  expect_error(msgdum_sampling_primary(x, geographic = TRUE), "coordinates")
  expect_error(site_coverage_curve(x, sizes = 3.2), "whole")
  site <- site_coverage_curve(x, sizes = c(3, 10), repeats = 2, seed = 12)
  expect_true(all(site$coverage[site$n_sites == 10] == 1))

  result <- msgdum_sampling_primary(x, c(2, 3), min_sets = 15, max_sets = 30,
                            reference_sets = 20, seed = 15)
  for (type in c("coverage", "space", "participation")) {
    figure <- plot(result, type = type)
    expect_s3_class(figure, "ggplot")
    expect_warning(ggplot2::ggplot_build(figure), NA)
  }
})

test_that("auto fits use the independent sample and cross-validation uses training sites", {
  set.seed(7)
  community <- matrix(sample.int(15, 120L, replace = TRUE), 20)
  environment <- data.frame(pH = 1:20, variable_only_in_validation = c(rep(0, 15), c(3, 5, 1, 4, 2)))
  fixed <- list(reference_sets = 40, max_sets = 90, exact_pairwise = FALSE, patience = 1)
  model <- msgdum(community, environment, order = 3, sampling = "auto",
                  n_sets = 25, sampling_control = fixed, seed = 9)
  design <- do.call(msgdum_sampling_primary, c(list(environment = environment, order = 3,
                                           min_sets = 25, seed = 9), fixed))
  expect_identical(model$training$design$idx, design$results[[1L]]$fresh_sets)
  part <- c(rep("training", 15), rep("validation", 5))
  cv <- msgdum_cv(model, folds = part, seed = 28, validation_n_sets = 15)
  expect_length(cv$sampling_diagnostics, 2)
  expect_true(all(vapply(seq_along(cv$partitions), function(i) {
    length(cv$partitions[[i]]$train) == length(cv$sampling_diagnostics[[i]]$participation)
  }, logical(1))))
  take <- which(vapply(cv$partitions, function(p) identical(p$train, 1:15), logical(1)))
  expect_length(take, 1L)
  modified <- model
  modified$settings$environment$pH[16:20] <- c(101, 107, 105, 112, 109)
  changed <- msgdum_cv(modified, folds = part, seed = 28, validation_n_sets = 15)
  expect_identical(cv$sampling_diagnostics[[take]], changed$sampling_diagnostics[[take]])
  expect_error(msgdum_cv(model, validation_sampling = "auto"), "training sites only")

  components <- msgdum_components(community, environment, order = 3, sampling = "auto",
                                  n_sets = 25, sampling_control = fixed, seed = 9)
  expect_identical(components$training$design$idx, design$results[[1L]]$fresh_sets)
  expect_true(all(is.finite(predict(components)$total)))
})

test_that("geographic coverage reuses mean pairwise distances on the declared scale", {
  x <- data.frame(a = 1:6)
  xy <- cbind(longitude = c(1, 2, 4, 7, 8, 10), latitude = rep(52, 6))
  out <- msgdum_sampling_primary(x, order = 3, coordinates = xy, lonlat = TRUE,
                         geographic = TRUE, min_sets = 30)
  result <- out$results[[1L]]
  distances <- coords_dist(xy, lonlat = TRUE)
  spread <- apply(result$sets, 1, function(i) mean(as.dist(distances[i, i])))
  scale <- out$geographic_scaling
  expect_equal(result$space[, "geographical_spread"], (spread - scale[1L]) / scale[2L])
  expect_equal(result$regression$fresh$columns, 10)
})

test_that("independent reference draws handle large subsets and complements", {
  for (k in c(40L, 65L, 99L, 100L)) {
    sets <- coverage_reference_cpp(100L, k, 6L)
    expect_identical(dim(sets), c(6L, k))
    expect_true(all(sets >= 1L & sets <= 100L))
    expect_true(all(apply(sets, 1L, function(i) all(diff(i) > 0))))
    if (k < 100L) expect_gt(nrow(unique(sets)), 1L)
  }
})
