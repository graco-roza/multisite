test_that("the number of combinations follows the formula and reverses", {
  m <- msgdum_combinations(3)
  expect_equal(m, ceiling(qchisq(.95, 12) * .95 / .05 * .95^2 / (1 - .95^2)))
  expect_equal(.precision_agreement(12, .05, m), .95, tolerance = 1e-4)
  expect_equal(msgdum_combinations(3, sampling = "species"), 2 * m, tolerance = 1e-3)
  expect_gt(msgdum_combinations(3, position = "nonlinear"), m)
  expect_gt(msgdum_combinations(3, r2 = .02), m)
  expect_gt(msgdum_combinations(3, geographic = TRUE), m)
  expect_error(msgdum_combinations(3, r2 = 0), "between zero and one")
  expect_error(msgdum_combinations(0), "predictors")
})

test_that("samples of the calculated size agree with all combinations", {
  sim <- simulate_metacommunity(60, 40, seed = 3)
  full <- msgdum(sim$community, sim$environment, order = 3, sampling = "exact")
  expect_equal(msgdum_precision(full)$agreement, 1)
  r2 <- full$engine$D2
  m <- msgdum_combinations(2, r2 = r2, agreement = .95)
  expect_lt(m, 2000)
  X <- cbind(1, full$training$design$dir, full$training$design$pos)
  colnames(X)[1] <- "intercept"
  predicted <- predict(full)
  agreement <- vapply(1:20, function(i) {
    b <- msgdum(sim$community, sim$environment, order = 3, n_sets = m, seed = i)$engine$coef
    cor(plogis(drop(X[, names(b)] %*% b)), predicted)
  }, 0)
  expect_gte(mean(agreement >= .95), .85)
})

test_that("the bootstrap accepts its own number of combinations and measures their noise", {
  sim <- simulate_metacommunity(40, 40, seed = 12)
  model <- msgdum(sim$community, sim$environment, order = 3, n_sets = 300, seed = 12)
  plain <- msgdum_bootstrap(model, draws = 30, cores = 1, checks = 0)
  checked <- msgdum_bootstrap(model, draws = 30, cores = 1)
  # Checks do not change the draws.
  expect_identical(plain$results[["3"]]$coefficients, checked$results[["3"]]$coefficients)
  expect_null(plain$results[["3"]]$repeats)
  expect_equal(dim(checked$results[["3"]]$repeats), c(20L, length(model$engine$coef)))
  expect_true(is.na(msgdum_precision(model, plain)$widening))
  few <- msgdum_precision(model, checked)
  larger <- msgdum_bootstrap(model, draws = 30, cores = 1, n_sets = 6000)
  many <- msgdum_precision(model, larger)
  expect_equal(c(few$bootstrap_sets, many$bootstrap_sets), c(300, 6000))
  expect_gt(few$widening, 2 * many$widening)
  expect_gt(few$bootstrap_sets_needed, 300)
  expect_no_error(msgdum_effects(model, uncertainty = larger))
  expect_output(print(many), "Widening of bootstrap intervals")
  expect_error(msgdum_bootstrap(model, draws = 3, n_sets = c(10, 20)), "one per model")
})

test_that("component models report both equations", {
  sim <- simulate_metacommunity(35, 40, seed = 12)
  models <- msgdum_components(sim$community, sim$environment, order = 2:3, n_sets = 400, seed = 4)
  uncertainty <- msgdum_bootstrap(models, draws = 10, cores = 1, n_sets = c(400, 800))
  p <- msgdum_precision(models, uncertainty)
  expect_equal(p$order, 2:3)
  expect_equal(p$bootstrap_sets, c(400, 800))
  e <- attr(p, "effects")
  expect_true(any(grepl("share:", e$effect)) && any(grepl("total:", e$effect)))
})
