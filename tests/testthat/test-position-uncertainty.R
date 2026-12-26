test_that("a mean over sites has its known variance at every order", {
  # The influence of a set is the mean of independent site values, so the
  # variance of the overall mean is the variance of a sample mean.
  set.seed(4)
  value <- rnorm(14)
  for (k in 2:5) {
    idx <- t(combn(14, k))
    psi <- matrix(rowMeans(matrix(value[idx], nrow(idx))) - mean(value))
    V <- .projection_covariance(psi, idx, rep(1, nrow(idx)), 14, exact = TRUE)
    expect_equal(drop(V), mean((value - mean(value))^2) / 14)
  }
})

test_that("sampling noise is removed from site influences", {
  set.seed(5)
  value <- rnorm(60)
  truth <- mean((value - mean(value))^2) / 60
  estimate <- replicate(40, {
    idx <- sample_sets(60, 4, n_sets = 400, seed = sample.int(1e6, 1))
    psi <- matrix(rowMeans(matrix(value[idx], nrow(idx))) - mean(value))
    c(.projection_covariance(psi, idx, rep(1, 400), 60, FALSE) - sum(psi^2) / 400^2)
  })
  expect_equal(mean(estimate), truth, tolerance = .1)
})

test_that("position intervals follow independent communities", {
  one <- function(seed) {
    sim <- simulate_metacommunity(60, 40, seed = seed)
    model <- msgdum(sim$community, sim$environment, order = 4, n_sets = 2000, seed = 1)
    .position_covariance(model)$total$covariance
  }
  V <- one(3)
  expect_equal(V, t(V))
  expect_true(all(eigen(V)$values >= 0))
  expect_true(all(diag(V) > 0))
})

test_that("position intervals need no bootstrap in any model", {
  sim <- simulate_metacommunity(35, 40, seed = 12)
  curved <- msgdum(sim$community, sim$environment, order = 3, n_sets = 400, position = "nonlinear",
                   coordinates = sim$coordinates, geographic = TRUE, seed = 1)
  effect <- msgdum_effects(curved)$position
  expect_true(all(effect$lower <= effect$contribution & effect$contribution <= effect$upper))
  parts <- msgdum_components(sim$community, sim$environment, order = 2:3, n_sets = 400, seed = 4)
  narrow <- msgdum_effects(parts, level = .5)$position
  wide <- msgdum_effects(parts, level = .95)$position
  expect_true(all(wide$upper - wide$lower > narrow$upper - narrow$lower))
  test <- msgdum_wald(parts)
  expect_equal(nrow(test), 8L)
  expect_false(anyNA(test$p_value))
  incidence <- msgdum(sim$community, sim$environment, type = "incidence", order = 3, n_sets = 400, seed = 1)
  expect_false(anyNA(msgdum_wald(incidence)$p_value))
})
