# Check the existing model-free functions independently of any feasibility wrapper.
library(multisite)
library(testthat)
options(testthat.edition = 3L)

expect_analytical_only <- function(expr) {
  local_mocked_bindings(
    msgdum = function(...) stop("unexpected model fit"),
    msgdum_fit_position = function(...) stop("unexpected position fit"),
    .gdum_stream_fit = function(...) stop("unexpected streamed fit"),
    .package = "multisite"
  )
  force(expr)
}
sites <- 14L
sim <- simulate_metacommunity(sites, 30, seed = 49)
env <- data.frame(x = seq_len(sites))
const <- matrix(c(3, 5, 1), sites, 3L, byrow = TRUE)
rare <- diag(80L)
rare[2L, 1L] <- 1
rare_env <- data.frame(x = seq_len(nrow(rare)))

test_that("a constant response has no structurally supported order", {
  out <- expect_analytical_only(zeta_order_information(const, env, orders = 2:4, seed = 5))
  expect_true(all(out$response_variance == 0))
  expect_false(any(out$candidate))
  forecast <- expect_analytical_only(msgdum_information(const, env, seed = 5))
  expect_identical(forecast$summary$status, "unresolved_boundary_response")
  expect_equal(forecast$summary$model_fits, 0)
})

test_that("unsupported and dependent predictors remain distinguishable", {
  constant <- data.frame(x = rep(1, sites))
  out <- expect_analytical_only(zeta_order_information(sim$comm, constant, orders = 2, seed = 5))
  expect_equal(out$unsupported_predictors, 1)
  expect_false(out$candidate)
  forecast <- expect_analytical_only(msgdum_information(sim$comm, constant, seed = 5))
  expect_identical(forecast$summary$status, "unresolved_basis")

  duplicate <- cbind(env, duplicate = env$x)
  suppressWarnings({
    out <- expect_analytical_only(zeta_order_information(sim$comm, duplicate, orders = 2, seed = 5))
    forecast <- expect_analytical_only(msgdum_information(sim$comm, duplicate, seed = 5))
  })
  expect_lt(out$design_rank, out$design_columns)
  expect_false(out$candidate)
  expect_identical(forecast$summary$status, "unresolved_rank")
})

test_that("small exact populations retain the population size", {
  out <- expect_analytical_only(msgdum_information(sim$comm, env, order = 2L,
    pilot_sets = 200L, exact_limit = 200L, seed = 5))
  expect_true(out$summary$exact)
  expect_equal(out$summary$recommended_sets, choose(sites, 2))
  expect_equal(out$summary$model_fits, 0)
})

test_that("the working pilot can be unresolved despite structural sharing", {
  out <- expect_analytical_only(msgdum_information(rare, rare_env, order = 2L, pilot_sets = 16L,
                                                   exact_limit = 0, seed = 5))
  expect_identical(out$summary$status, "unresolved_boundary_response")
  expect_true(is.na(out$summary$recommended_sets))
  expect_equal(out$summary$model_fits, 0)
  expect_gt(multisite:::zeta_order_support(rare, 2)$sharing_lower, 0)
})
