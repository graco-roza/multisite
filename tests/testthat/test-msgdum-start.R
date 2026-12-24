test_that("a starting fit uses the chosen budget and original sampling weights", {
  sim <- simulate_metacommunity(35, 40, seed = 12)
  args <- list(community = sim$community, environment = sim$environment, order = 3,
               budgets = c(200, 400), reference_sets = 250,
               strategies = "species", position = "linear", seed = 42)
  start <- do.call(msgdum_start, args)
  plan <- do.call(msgdum_start, c(args, list(fit = FALSE)))
  expect_identical(start$plan, plan$plan)
  expect_equal(start$audit, plan$audit)
  expect_null(plan$model)
  expect_identical(start$pilot$draws, c(200L, 400L))
  expect_true(all(diff(start$pilot$joint_coverage) >= 0))
  expect_true(start$plan$n_sets %in% c(200L, 400L))

  direct <- msgdum(sim$community, sim$environment, order = 3, sampling = "species",
                   position = "linear", n_sets = start$plan$n_sets, seed = start$plan$seed)
  expect_identical(start$model$training$design$idx, direct$training$design$idx)
  expect_identical(start$model$training$weights, direct$training$weights)
  expect_equal(predict(start$model), predict(direct))
})

test_that("small combination populations can use a verified exact fit", {
  sim <- simulate_metacommunity(12, 35, seed = 12)
  start <- msgdum_start(sim$community, sim$environment, order = 3, budgets = c(100, 300),
                        reference_sets = 250, fit = FALSE, seed = 12)
  expect_identical(start$plan$sampling, "exact")
  expect_equal(start$plan$n_sets, choose(12, 3))
  expect_equal(start$plan$estimated_uniform_sets, choose(12, 3))
  expect_true(start$audit$passed)
})

test_that("rare sharing can favour species-informed starts with balanced weights", {
  pilot <- data.frame(
    sampling = c("random", "species"), draws = 3000,
    ess_fraction = c(1, .49), passed = FALSE, site_coverage = 1,
    environmental_coverage = c(.60, .595), joint_coverage = .65,
    response_coverage = .95, shared_fraction = c(.01, .50),
    marginal_distance = .04, projected_distance = .05
  )
  reference <- data.frame(sufficient_precision = TRUE, reference_shared_fraction = .01)
  options <- list(distribution_tolerance = .10)
  expect_identical(.start_select(pilot, reference, options, .4)$sampling, "species")
  pilot$projected_distance[2] <- .20
  expect_identical(.start_select(pilot, reference, options, .4)$sampling, "random")
})

test_that("unattained coverage is extrapolated without capping combination counts", {
  p <- data.frame(sampling = "random", draws = c(1000, 2000),
                  environmental_coverage = c(.05, .09),
                  response_coverage = c(.9, .92), joint_coverage = c(0, .1))
  result <- .start_estimates(p, .8, 1500)
  expect_gt(result$estimated_sets[1], result$optimistic_sets[1])
  expect_equal(result$estimated_sets[2], 1000)
  expect_true(is.na(result$estimated_sets[3]))
})
