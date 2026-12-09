data("amazon_fish", package = "multisite")

test_that("all workflow samplers use the validated groups and weights", {
  x <- amazon_fish$community[1:12, ]
  env <- amazon_fish$environment[1:12, ]
  k <- 3L
  budget <- 70L
  strata <- rep(1:3, each = 4L)
  for (method in c("random", "balanced", "species", "environmental", "exact")) {
    model <- msgdum(x, env, order = k, sampling = method, n_sets = budget, seed = 12L, strata = strata)
    set.seed(12L)
    idx <- switch(method,
      random = sample_sets(nrow(x), k, M = budget),
      balanced = sample_sets_balanced(nrow(x), k, M = budget, design = "site"),
      environmental = sample_sets_balanced(nrow(x), k, M = budget, design = "environment", strata = strata),
      exact = t(combn(nrow(x), k)),
      species = sample_sets_species(x, k, M = budget)
    )
    weights <- if (method == "species") idx$sampling_weights else rep(1, nrow(idx))
    if (method == "species") idx <- idx$idx
    d <- ugdm_position_design(ugdm_design(env, idx), env, "nonlinear")
    r <- ugdm_response(x, idx, "relative")
    fit <- ugdm_fit_position(d, r$y, r$trials, sampling_weights = weights, ridge = .001)
    expect_equal(model$training$design$idx, idx)
    expect_equal(model$training$weights, weights)
    expect_equal(predict(model), ugdm_predict(fit, d))
  }
})

test_that("incidence, coherent components and importance agree with the engines", {
  x <- amazon_fish$community[1:12, ]
  env <- amazon_fish$environment[1:12, ]
  fit <- msgdum(x, env, type = "incidence")
  idx <- sample_sets(nrow(x), 2)
  response <- ugdm_response(x, idx, "total")
  design <- ugdm_position_design(ugdm_design(env, idx), env, "nonlinear")
  engine <- ugdm_fit_position(design, response$y, response$trials, ridge = .001)
  expect_equal(predict(fit), ugdm_predict(engine, design))
  attribution <- ugdm_within_order_importance(engine, design, response$y, response$trials)
  expect_equal(msgdum_importance(fit)$predictors$absolute, unname(attribution$predictors$absolute))
  expect_s3_class(plot(fit), "ggplot")

  fit <- msgdum_components(x, env, order = 3, sampling = "species", n_sets = 100, seed = 8)
  sets <- sample_sets_species(x, 3, M = 100, seed = 8)
  design <- ugdm_component_design(env, sets$idx)
  response <- ugdm_component_response(x, sets$idx)
  engine <- ugdm_fit_components(design, response, sampling_weights = sets$sampling_weights)
  expect_equal(predict(fit), ugdm_predict_components(engine, design))
  expect_equal(predict(fit)$total, predict(fit)$occupancy + predict(fit)$heterogeneity)
  attribution <- ugdm_component_importance(engine, design, response,
    evaluation_sampling_weights = sets$sampling_weights)
  expect_equal(msgdum_importance(fit)$predictors, attribution$predictors)
})

test_that("cross-validation fits training sites only and computes the established D2", {
  x <- amazon_fish$community[1:16, ]
  env <- amazon_fish$environment[1:16, ]
  folds <- rep(1:4, 4)
  cv <- msgdum_cv(msgdum(x, env), folds = folds, sampling = "exact", validation_sampling = "exact")
  part <- cv$partitions[[1L]]
  expect_length(intersect(part$train, part$test), 0)
  expect_equal(sort(unlist(lapply(cv$partitions, "[[", "test"))), 1:16)
  train <- sample_sets(length(part$train), 2)
  test <- sample_sets(length(part$test), 2)
  e <- env[part$train, ]
  v <- env[part$test, ]
  y <- ugdm_response(x[part$train, ], train, "relative")
  target <- ugdm_response(x[part$test, ], test, "relative")
  b <- ugdm_design(e, train)
  d <- ugdm_position_design(b, e, "nonlinear")
  fit <- ugdm_fit_position(d, y$y, y$trials, ridge = .001)
  pred <- ugdm_predict(fit, ugdm_position_design(ugdm_design(v, test, ref = b), v, "nonlinear"))
  expect_equal(cv$predictions$predicted[cv$predictions$fold == "1"], pred)
  null <- .binom_dev(target$y, rep(mean(y$y), length(pred)), target$trials)
  expect_equal(cv$scores$D2[1], 1 - .binom_dev(target$y, pred, target$trials) / null)
  expect_s3_class(plot(cv), "ggplot")
  expect_error(msgdum_cv(msgdum(x, env, order = 3), folds = 8), "Too few sites")
})

test_that("biodiversity wrappers preserve exact values", {
  d <- amazon_fish
  x <- d$community[1:12, ]
  expect_equal(zeta_diversity(x, 5)$zeta, zeta_curve(x, 5)$zeta)
  expect_equal(zeta_species(x, 3)$expected_minimum,
               expected_species_contributions(x, 3, "relative")$expected_minimum)
  expect_equal(lczd(x)$LCZD, zeta_lczd(x, 2)$LCZD)
  expect_equal(local_retention(x, 5)$profile, zeta_local_retention(x, "relative", 5)$profile)
  p <- zeta_partition(x, 2:3)
  expect_equal(p$C, zeta_curve(x, 3, "abundance")$zeta[2:3])
  expect_equal(p$C + p$O + p$H, rep(1, 2))
})

test_that("cross-validation supports repeated random, spatial and weighted evaluation", {
  x <- amazon_fish$community[1:24, ]
  env <- amazon_fish$environment[1:24, ]
  model <- msgdum(x, env, order = 3, n_sets = 90, seed = 12)
  random <- msgdum_cv(model, method = "repeated_random", repeats = 3, seed = 4)
  expect_length(random$partitions, 3)
  expect_s3_class(plot(random), "ggplot")
  folds <- rep(c("west", "east"), each = 12)
  spatial <- msgdum_cv(model, method = "spatial", folds = folds, seed = 4,
                       validation_sampling = "species")
  expect_equal(length(spatial$partitions), 2)
  expect_true(any(spatial$predictions$weight != 1))
  expect_equal(spatial$partitions[[1]]$test, which(folds == "west"))
})
