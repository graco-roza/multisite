test_that("Bayesian bootstrap refits share site weights and retain the original basis", {
  sim <- simulate_metacommunity(35, 40, seed = 12)
  community <- cbind(sim$community, persistent = 1)
  models <- lapply(2:3, function(k) {
    msgdum(community, sim$environment, order = k, n_sets = 250, coordinates = sim$coordinates,
           geographic = TRUE, position = "linear", seed = 12)
  })
  set.seed(9)
  initial_seed <- .Random.seed
  uncertainty <- msgdum_bootstrap(models, draws = 6, seed = 31)
  expect_identical(.Random.seed, initial_seed)
  expect_identical(uncertainty, msgdum_bootstrap(models, draws = 6, seed = 31, cores = 1))
  expect_identical(names(uncertainty$results), c("2", "3"))
  expect_equal(colMeans(uncertainty$site_weights), rep(1, 6))
  for (model in models) {
    k <- model$settings$order
    draw <- uncertainty$results[[as.character(k)]]
    expect_true(all(draw$converged))
    expect_true(all(is.na(draw$failure)))
    expect_identical(draw$estimate, model$engine$coef)
    expect_identical(colnames(draw$coefficients), names(draw$estimate))
    m <- nrow(model$training$design$idx)
    group <- sample_sets_weighted(uncertainty$site_weights[, 1L], k, n_sets = m,
                                  seed = uncertainty$group_seeds[1L])
    response <- msgdum_response(community, group, "relative")
    base <- msgdum_design(sim$environment, group, site_distances(sim$coordinates), reference = model$training$base)
    design <- msgdum_position_design(base, sim$environment, "linear")
    refit <- msgdum_fit_position(design, response$y, response$trials, ridge = model$settings$ridge,
                                 start = model$engine)
    expect_equal(draw$coefficients[1L, ], refit$coef)
  }
  expect_error(msgdum_bootstrap(c(models, models[1L]), draws = 2), "distinct orders")
  different <- models[[2L]]
  different$settings$environment[1L, 1L] <- -100
  expect_error(msgdum_bootstrap(list(models[[1L]], different), draws = 2), "same site data")
  expect_error(msgdum_bootstrap(structure(list(), class = "msgdum"), draws = 2), "additive")
})

test_that("pointwise GDUM intervals evaluate whole fitted curves", {
  sim <- simulate_metacommunity(35, 40, seed = 14)
  community <- cbind(1L * (sim$community > 0), persistent = 1L)
  model <- msgdum(community, sim$environment, type = "incidence", order = 3, n_sets = 280,
                  position = "nonlinear", coordinates = sim$coordinates, geographic = FALSE, seed = 14)
  uncertainty <- msgdum_bootstrap(model, draws = 8, level = .8, seed = 31)
  draw <- uncertainty$results[["3"]]
  expect_true(all(draw$converged))
  original <- msgdum_effects(model)
  effects <- msgdum_effects(model, uncertainty = uncertainty)
  expect_identical(effects$spread$transformation, original$spread$transformation)
  expect_identical(effects$position$contribution, original$position$contribution)
  d <- model$training$design
  spline <- d$basis$splines[[1L]]
  limits <- attr(spline, "Boundary.knots")
  S <- predict(spline, seq(limits[1L], limits[2L], length.out = 200L))[, 1:3]
  S <- sweep(S, 2L, S[1L, ], "-")
  expected <- t(apply(S %*% t(draw$coefficients[, 2:4]), 1L, quantile,
                      probs = c(.1, .9), names = FALSE))
  first <- effects$spread[effects$spread$predictor == names(sim$environment)[1L], ]
  expect_equal(cbind(first$lower, first$upper), expected)
  expect_equal(c(first$lower[1L], first$upper[1L]), c(0, 0))
  expect_true(all(diff(first$lower) >= -1e-12 & diff(first$upper) >= -1e-12))
  expect_s3_class(plot(model, type = "gdum", uncertainty = uncertainty), "patchwork")

  changed <- model
  changed$engine$coef[1L] <- changed$engine$coef[1L] + 1
  expect_error(msgdum_effects(changed, uncertainty = uncertainty), "this fitted model")
  uncertainty$results[["3"]]$converged[1L] <- FALSE
  omitted <- msgdum_effects(model, uncertainty = uncertainty)
  expect_true(all(is.na(omitted$spread$lower)))
  # Position intervals do not depend on the refits.
  expect_equal(omitted$position$upper, effects$position$upper)
})

test_that("failed Bayesian bootstrap refits are recorded", {
  sim <- simulate_metacommunity(30, 40, seed = 13)
  model <- msgdum(cbind(sim$community, persistent = 1), sim$environment, n_sets = 100, seed = 13)
  local_mocked_bindings(msgdum_fit_position = function(...) stop("Mock failure"))
  result <- msgdum_bootstrap(model, draws = 3, cores = 1)$results[["2"]]
  expect_true(all(!result$converged))
  expect_identical(result$failure, rep("Mock failure", 3L))
  expect_true(all(is.na(result$coefficients)))
})

test_that("large bootstrap draws preserve the product-weighted law", {
  w <- c(.25, 1, 2, 4, 0)
  set.seed(23)
  idx <- multisite:::cps_sets_dp_cpp(w, 2L, 40000L)
  expect_true(all(idx[, 1L] < idx[, 2L] & idx[, 2L] < 5L))
  pairs <- t(combn(4L, 2L))
  expected <- w[pairs[, 1L]] * w[pairs[, 2L]]
  observed <- vapply(seq_len(nrow(pairs)), function(i) {
    mean(idx[, 1L] == pairs[i, 1L] & idx[, 2L] == pairs[i, 2L])
  }, numeric(1L))
  expect_lt(max(abs(observed - expected / sum(expected))), .01)
})

test_that("the large-fit objective and score match the working binomial criterion", {
  set.seed(19)
  X <- cbind(1, matrix(rnorm(6000), 1000))
  y <- runif(1000)
  w <- runif(1000)
  w <- w / sum(w)
  coef <- c(-2, rnorm(6))
  eta <- drop(X %*% coef)
  fast <- multisite:::gdum_loss_score_cpp(X, y, w, coef)
  expect_equal(fast$loss, sum(w * (multisite:::.softplus(eta) - y * eta)), tolerance = 1e-14)
  expect_equal(fast$score, drop(crossprod(X, w * (plogis(eta) - y))), tolerance = 1e-14)
})

test_that("weighted pair aggregation preserves a full-budget bootstrap refit", {
  sim <- simulate_metacommunity(150, 40, seed = 12)
  community <- cbind(sim$community, persistent = 1)
  model <- msgdum(community, sim$environment, n_sets = 10000L,
                  position = "linear", seed = 12)
  uncertainty <- msgdum_bootstrap(model, draws = 2L, seed = 111L, cores = 1L)
  draw <- uncertainty$results[["2"]]
  idx <- withr::with_seed(uncertainty$group_seeds[1L],
    cps_sets_dp_cpp(uncertainty$site_weights[, 1L], 2L, 10000L))
  base <- msgdum_design(sim$environment, idx, reference = model$training$base)
  design <- msgdum_position_design(base, sim$environment, "linear")
  response <- msgdum_response(community, idx, "relative")
  full <- msgdum_fit_position(design, response$y, response$trials,
    ridge = model$settings$ridge, start = model$engine)
  expect_true(full$converged && draw$converged[1L])
  expect_equal(draw$coefficients[1L, ], full$coef, tolerance = 1e-7)
})
