test_that("compact position features retain the original score and optimum", {
  sim <- simulate_metacommunity(35L, 40L, seed = 12L)
  community <- cbind(sim$community, persistent = 1)
  env <- sim$environment
  idx <- sample_sets(nrow(env), 3L, n_sets = 1000L, seed = 11L)
  y <- msgdum_response(community, idx, "relative")$y
  w <- seq(1, 2, length.out = length(y))
  for (position in c("linear", "nonlinear")) {
    for (distance in list(NULL, site_distances(sim$coordinates))) {
      base <- msgdum_design(env, idx, distance,
        dist_range = if (!is.null(distance)) .pair_distance_range(distance))
      design <- msgdum_position_design(base, env, position)
      template_base <- msgdum_design(env, idx[1L, , drop = FALSE], distance, reference = base)
      template <- msgdum_position_design(template_base, env, position)
      compact <- .gdum_compact_design(template, template_base, env, distance, idx)
      X <- .position_layout(design, TRUE)$X
      b <- seq(-.2, .5, length.out = ncol(X))
      native <- gdum_stream_score_cpp(.gdum_stream_input(compact), b, y, w / sum(w))
      dense <- gdum_loss_score_cpp(X, y, w / sum(w), b)
      expect_equal(native, dense, tolerance = 1e-12)
      expect_equal(.gdum_stream_predict(compact, b, "link"), drop(X %*% b), tolerance = 1e-12)
      a <- msgdum_fit_position(design, y, ridge = .002, trials = w)
      s <- .gdum_stream_fit(compact, y, w, NULL, .002)
      expect_true(a$converged && s$converged)
      expect_equal(a$coef, s$coef, tolerance = 1e-6)
      expect_equal(a$D2, s$D2, tolerance = 1e-8)
      expect_equal(msgdum_predict(s, compact), msgdum_predict(a, design), tolerance = 1e-7)
    }
  }
})

test_that("public fitting, prediction, validation and bootstrap use a compact design", {
  sim <- simulate_metacommunity(30L, 40L, seed = 19L)
  community <- cbind(sim$community, persistent = 1)
  fit <- function() msgdum(community, sim$environment, order = 3, n_sets = 250,
    position = "linear", coordinates = sim$coordinates, geographic = TRUE, seed = 12)
  dense <- fit()
  reference <- msgdum_cv(dense, folds = 3, seed = 19)
  u <- msgdum_bootstrap(dense, draws = 3L, seed = 13L, cores = 1L)
  testthat::local_mocked_bindings(.gdum_use_compact = function(...) TRUE)
  streamed <- fit()
  expect_s3_class(streamed$training$design, "ugdm_compact_position_design")
  expect_equal(predict(dense), predict(streamed), tolerance = 1e-7)
  expect_equal(msgdum_effects(dense)$spread, msgdum_effects(streamed)$spread, tolerance = 1e-6)
  validation <- msgdum_cv(streamed, folds = 3, seed = 19)
  expect_equal(reference$scores, validation$scores, tolerance = 1e-5)
  expect_equal(reference$predictions, validation$predictions, tolerance = 1e-7)
  v <- msgdum_bootstrap(streamed, draws = 3L, seed = 13L, cores = 1L)
  expect_identical(v$results[["3"]]$converged, u$results[["3"]]$converged)
  expect_equal(v$results[["3"]]$coefficients, u$results[["3"]]$coefficients, tolerance = 1e-6)
})

test_that("native random model groups reproduce the sample.int stream", {
  for (k in c(2L, 3L, 8L, 32L)) {
    set.seed(123L)
    expected <- t(replicate(500L, sample.int(1055L, k)))
    seed <- .Random.seed
    set.seed(123L)
    expect_identical(uniform_model_sets_cpp(1055L, k, 500L), expected)
    expect_identical(.Random.seed, seed)
  }
})
