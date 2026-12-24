test_that("the information diagnostic is seeded and performs no fits", {
  sim <- simulate_metacommunity(35, 40, seed = 12)
  local_mocked_bindings(
    msgdum = function(...) stop("unexpected fit"),
    .msgdum_fit = function(...) stop("unexpected fit"),
    msgdum_fit_position = function(...) stop("unexpected fit"),
    .gdum_stream_fit = function(...) stop("unexpected fit"),
    msgdum_bootstrap = function(...) stop("unexpected bootstrap")
  )
  set.seed(778)
  before <- .Random.seed
  a <- msgdum_information(sim$community, sim$environment, order = 3, pilot_sets = 512,
                          exact_limit = 0, seed = 12)
  b <- msgdum_information(sim$community, sim$environment, order = 3, pilot_sets = 512,
                          exact_limit = 0, seed = 12, tolerance = .025)
  again <- msgdum_information(sim$community, sim$environment, order = 3, pilot_sets = 512,
                              exact_limit = 0, seed = 12)
  expect_identical(.Random.seed, before)
  expect_identical(a$terms, again$terms)
  expect_identical(a$pilots, again$pilots)
  expect_identical(a$summary$model_fits, 0L)
  expect_gte(b$summary$recommended_sets, a$summary$recommended_sets)
  expect_equal(a$pilots$columns, rep(1 + 4 * ncol(sim$environment), 2))
  expect_true(all(a$terms$conservative_sets >= a$terms$required_sets))
})

test_that("contrasts recover native position, spread and geographic indexing", {
  sim <- simulate_metacommunity(35, 40, seed = 12)
  xy <- cbind(seq_len(nrow(sim$community)), sin(seq_len(nrow(sim$community))))
  model <- msgdum(sim$community, sim$environment, order = 3, n_sets = 512, position = "linear",
                  coordinates = xy, geographic = TRUE, ridge = 0, seed = 12)
  d <- model$training$design
  c <- .information_contrasts(d, 101L)
  effects <- msgdum_effects(model, n_grid = 101)
  values <- drop(c$matrix %*% model$engine$coef)
  expect_length(model$engine$coef, 1 + 4 * ncol(sim$environment) + 3)
  expect_equal(values[c$grid$effect == "spread"],
               effects$spread$transformation[effects$spread$predictor != "Geographic distance"])
  first <- c$blocks[[1L]]
  scale <- d$basis$scale[[1L]]
  expect_equal(diff(range(first$C[, first$columns])), diff(range(sim$environment[[1L]])) / scale)
  expect_equal(utils::tail(values[c$grid$effect == "position" &
                                  c$grid$predictor == names(sim$environment)[1L]], 1),
               effects$position$estimate[1L] * diff(range(sim$environment[[1L]])) / scale)
  geo <- utils::tail(c$blocks, 1L)[[1L]]
  expect_identical(geo$columns, grep("^distance_f", names(model$engine$coef)))
  expect_equal(utils::tail(values, 1), sum(model$engine$coef[geo$columns]))
  expect_true(all(model$engine$strengths == 0))
})

test_that("rank, constant and boundary conditions are identified without regularisation", {
  n <- 18L
  sim <- simulate_metacommunity(n, 35, seed = 12)
  env <- data.frame(a = sim$environment[[1L]], b = sim$environment[[1L]])
  expect_warning(a <- msgdum_information(sim$community, env, pilot_sets = 256, exact_limit = 0),
                 "Predictors are linearly dependent")
  expect_identical(a$summary$status, "unresolved_rank")
  expect_true(is.na(a$summary$recommended_sets))
  constant <- msgdum_information(cbind(1, diag(n)), sim$environment, pilot_sets = 256, exact_limit = 0)
  expect_identical(constant$summary$status, "unresolved_constant_response")
  boundary <- msgdum_information(diag(n), sim$environment, pilot_sets = 256, exact_limit = 0)
  expect_identical(boundary$summary$status, "unresolved_boundary_response")
  mixed <- msgdum_information(diag(2)[rep(1:2, each = n / 2), ], sim$environment,
                              pilot_sets = 256, exact_limit = 0, type = "incidence")
  expect_identical(mixed$summary$status, "extrapolated")
  expect_true(all(mixed$pilots$response_mean > 0 & mixed$pilots$response_mean < 1))
})

test_that("feasible exact enumeration avoids extrapolating plan size", {
  sim <- simulate_metacommunity(24, 35, seed = 12)
  a <- msgdum_information(sim$community, sim$environment, pilot_sets = 512, exact_limit = 300)
  expect_identical(a$summary$status, "exact")
  expect_equal(a$summary$recommended_sets, choose(24, 2))
  expect_identical(a$summary$model_fits, 0L)
  expect_true(a$summary$exact)
})

test_that("incidence pilots use the same trial-weighted response as the fit", {
  sim <- simulate_metacommunity(24, 35, seed = 12)
  idx <- t(utils::combn(nrow(sim$community), 2))
  response <- msgdum_response(sim$community, idx, component = "total")
  info <- msgdum_information(sim$community, sim$environment, type = "incidence", pilot_sets = 512,
                             exact_limit = nrow(idx), seed = 12)
  expect_equal(info$summary$response_mean, weighted.mean(response$y, response$trials))
  expect_equal(info$summary$response_variance, var(response$y))
})

test_that("a degenerate site predictor returns an unresolved basis decision", {
  sim <- simulate_metacommunity(24, 35, seed = 12)
  env <- data.frame(constant = rep(1, nrow(sim$community)))
  info <- msgdum_information(sim$community, env, pilot_sets = 128)
  expect_identical(info$summary$status, "unresolved_basis")
  expect_match(info$summary$detail, "constant")
  expect_true(is.na(info$summary$recommended_sets))
  expect_identical(info$summary$model_fits, 0L)
})

test_that("simultaneous forecasts use common pilots and preserve the caller seed", {
  sim <- simulate_metacommunity(35, 40, seed = 12)
  methods <- c("pointwise", "bonferroni", "gaussian")
  local_mocked_bindings(
    msgdum = function(...) stop("unexpected fit"),
    .gdum_stream_fit = function(...) stop("unexpected fit"),
    msgdum_fit_position = function(...) stop("unexpected fit")
  )
  set.seed(778)
  before <- .Random.seed
  common <- list(community = sim$community, environment = sim$environment, order = 3,
                 pilot_sets = 512, exact_limit = 0, seed = 12)
  both <- do.call(msgdum_information, c(common, list(method = methods)))
  single <- do.call(msgdum_information, common)
  again <- do.call(msgdum_information, c(common, list(method = methods)))
  expect_identical(before, .Random.seed)
  expect_identical(both$pilots, single$pilots)
  expect_identical(both$critical, again$critical)
  expect_identical(both$summary$recommended_sets[1], single$summary$recommended_sets)
  expect_true(all(both$summary$model_fits == 0))
  observed <- setNames(both$summary$recommended_sets, both$summary$method)
  expect_gte(observed[["gaussian"]], observed[["pointwise"]])
  expect_lte(observed[["gaussian"]], observed[["bonferroni"]])
})

test_that("the joint Gaussian approach accounts for identical contrasts", {
  C <- matrix(rep(c(0, 1, 0), 20), ncol = 3, byrow = TRUE)
  contrasts <- list(blocks = list(list(C = rbind(0, C), grid = data.frame(effect = "spread"))))
  set.seed(112)
  critical <- .information_critical(list(variance = 1, covariance = diag(3)),
                                    contrasts, c("pointwise", "gaussian", "bonferroni"),
                                    .95, 16000L)
  expect_equal(critical[["gaussian"]], qnorm(.975), tolerance = .04)
  expect_lt(critical[["gaussian"]], critical[["bonferroni"]])
})

test_that("support uses order-specific group means and raw spread", {
  sim <- simulate_metacommunity(35, 40, seed = 12)
  n <- nrow(sim$community)
  k <- 5L
  m <- 512L
  seed <- 419L
  local_mocked_bindings(
    msgdum = function(...) stop("unexpected fit"),
    .gdum_stream_fit = function(...) stop("unexpected fit"),
    msgdum_fit_position = function(...) stop("unexpected fit")
  )
  result <- msgdum_information(sim$community, sim$environment, order = k, pilot_sets = m, seed = seed,
                              exact_limit = 0, target = "supported", support = .90,
                              method = "gaussian", gaussian_draws = 128L)
  idx <- withr::with_seed(seed, {
    uniform_model_sets_cpp(n, k, m)
    uniform_model_sets_cpp(n, k, m)
    uniform_model_sets_cpp(n, k, m)
  })
  x <- sim$environment[[1L]]
  sets <- matrix(x[idx], nrow = m)
  means <- rowMeans(sets)
  gaps <- apply(sets, 1, function(z) mean(as.dist(dist(z))))
  expect_equal(as.numeric(result$support[1L, c("lower", "upper")]),
               as.numeric(quantile(means, c(.05, .95))))
  row <- which(result$support$effect == "spread")[1L]
  expect_equal(as.numeric(result$support[row, c("lower", "upper")]),
               as.numeric(quantile(gaps, c(.05, .95))))
  expect_equal(result$summary$model_fits, 0)
})

test_that("supported spread anchors the actual aggregated basis", {
  sim <- simulate_metacommunity(40, 35, seed = 34)
  idx <- sample_sets(40, 3, 512, seed = 19)
  base <- msgdum_design(sim$environment, idx)
  design <- msgdum_position_design(base, sim$environment, "linear")
  support <- .information_supported(design, sim$environment, NULL, .95, 31L, "rms")
  expect_true(all(vapply(support$blocks, function(b) all(b$C[1L, ] == 0), logical(1))))
  b <- support$blocks[[ncol(sim$environment) + 1L]]
  expect_true(all(b$C[, -b$columns] == 0))
  expect_equal(unname(.information_spread_summary(rep(1, 5), matrix(2, 5, 3),
                                                  rep(1, 4), c(1, 1))),
               matrix(2, 4, 3))
})

test_that("prediction contrasts use whole design rows and the inverse-link derivative", {
  sim <- simulate_metacommunity(40, 35, seed = 34)
  idx <- sample_sets(40, 3, 512, seed = 19)
  design <- msgdum_position_design(msgdum_design(sim$environment, idx), sim$environment, "linear")
  contrast <- .information_prediction(design)
  X <- .position_layout(design, TRUE)$X
  y <- msgdum_response(sim$community, idx, "relative")$y
  original <- contrast
  original$response_scale <- FALSE
  a <- .information_pilot(X, y, rep(1, nrow(X)), original)
  b <- .information_pilot(X, y, rep(1, nrow(X)), contrast)
  expect_identical(contrast$matrix, X)
  expect_equal(b$variance / a$variance, (mean(y) * (1 - mean(y)))^2)
  expect_error(msgdum_information(sim$community, sim$environment, error = "rms"), "Gaussian")
  expect_error(msgdum_information(sim$community, sim$environment, target = "supported", support = 1),
               "less than one")
})
