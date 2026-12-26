test_that("position is tested without a bootstrap and spread with one", {
  sim <- simulate_metacommunity(40, 40, seed = 12)
  model <- msgdum(sim$community, sim$environment, order = 3, n_sets = 500, seed = 12)
  uncertainty <- msgdum_bootstrap(model, draws = 30, cores = 1)
  test <- msgdum_wald(model, uncertainty)
  expect_named(test, c("order", "predictor", "term", "statistic", "df", "p_value"))
  expect_equal(nrow(test), 4L)
  alone <- msgdum_wald(model)
  expect_equal(alone$term, rep("position", 2L))
  expect_equal(alone$p_value, test$p_value[test$term == "position"])
  first <- names(sim$environment)[1L]
  row <- test[test$predictor == first & test$term == "position", ]
  effect <- msgdum_effects(model, level = 1 - row$p_value)$position
  # An interval at this level ends at zero.
  expect_equal(min(abs(unlist(effect[effect$predictor == first, c("lower", "upper")]))), 0, tolerance = 1e-6)
  columns <- paste0(first, "_f", 1:3)
  b <- model$engine$coef[columns]
  V <- cov(uncertainty$results[["3"]]$coefficients[, columns])
  on <- diag(V) > 0
  expect_equal(test$statistic[test$predictor == first & test$term == "spread"], drop(b[on] %*% solve(V[on, on]) %*% b[on]))
  expect_error(msgdum_wald(msgdum(sim$community, sim$environment, order = 2), uncertainty), "belong to this")
})

test_that("coefficients that are always zero leave the test", {
  set.seed(1)
  draws <- cbind(rnorm(50, 2), 0, rnorm(50, 1))
  test <- .wald_test(c(2, 0, 1), cov(draws))
  expect_equal(test$df, 2L)
  expect_equal(test$statistic, drop(c(2, 1) %*% solve(cov(draws[, c(1, 3)])) %*% c(2, 1)))
  expect_equal(.wald_test(c(0, 0), matrix(0, 2, 2))$p_value, 1)
  expect_true(is.na(.wald_test(c(1, 1), matrix(1, 2, 2))$p_value))
})

test_that("Wald tests cover curves, distance, components and several orders", {
  sim <- simulate_metacommunity(35, 40, seed = 12)
  curved <- msgdum(sim$community, sim$environment, order = 3, n_sets = 400, position = "nonlinear",
                   coordinates = sim$coordinates, geographic = TRUE, seed = 1)
  test <- msgdum_wald(curved, msgdum_bootstrap(curved, draws = 20, cores = 1, checks = 0))
  expect_true("distance" %in% test$predictor)
  expect_true(all(test$df[test$term == "position"] == 3L))
  parts <- msgdum_components(sim$community, sim$environment, order = 2:3, n_sets = 400, seed = 4)
  test <- msgdum_wald(parts, msgdum_bootstrap(parts, draws = 20, cores = 1, checks = 0))
  expect_equal(nrow(test), 16L)
  expect_setequal(test$equation, c("total", "share"))
})
