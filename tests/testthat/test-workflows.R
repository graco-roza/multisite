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
      random = sample_sets(nrow(x), k, n_sets = budget),
      balanced = sample_sets_balanced(nrow(x), k, n_sets = budget, design = "site"),
      environmental = sample_sets_balanced(nrow(x), k, n_sets = budget, design = "environment", strata = strata),
      exact = t(combn(nrow(x), k)),
      species = sample_sets_species(x, k, n_sets = budget)
    )
    weights <- if (method == "species") idx$sampling_weights else rep(1, nrow(idx))
    if (method == "species") idx <- idx$idx
    d <- msgdum_position_design(msgdum_design(env, idx), env, "linear")
    r <- msgdum_response(x, idx, "relative")
    fit <- msgdum_fit_position(d, r$y, r$trials, sampling_weights = weights, ridge = 0)
    expect_equal(model$training$design$idx, idx)
    expect_equal(model$training$weights, weights)
    expect_equal(predict(model), msgdum_predict(fit, d))
  }
})

test_that("incidence, coherent components and importance agree with the engines", {
  x <- amazon_fish$community[1:12, ]
  env <- amazon_fish$environment[1:12, ]
  fit <- msgdum(x, env, type = "incidence")
  idx <- sample_sets(nrow(x), 2)
  response <- msgdum_response(x, idx, "total")
  design <- msgdum_position_design(msgdum_design(env, idx), env, "linear")
  engine <- msgdum_fit_position(design, response$y, response$trials, ridge = 0)
  expect_equal(predict(fit), msgdum_predict(engine, design))
  attribution <- msgdum_within_order_importance(engine, design, response$y, response$trials)
  expect_equal(msgdum_importance(fit)$predictors$absolute, unname(attribution$predictors$absolute))
  expect_s3_class(plot(fit), "ggplot")

  fit <- msgdum_components(x, env, order = 3, sampling = "species", n_sets = 100, seed = 8)
  sets <- sample_sets_species(x, 3, n_sets = 100, seed = 8)
  design <- msgdum_component_design(env, sets$idx)
  response <- msgdum_component_response(x, sets$idx)
  engine <- msgdum_fit_components(design, response, sampling_weights = sets$sampling_weights)
  expect_equal(predict(fit), msgdum_predict_components(engine, design))
  expect_equal(predict(fit)$total, predict(fit)$occupancy + predict(fit)$heterogeneity)
  attribution <- msgdum_component_importance(engine, design, response,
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
  y <- msgdum_response(x[part$train, ], train, "relative")
  target <- msgdum_response(x[part$test, ], test, "relative")
  b <- msgdum_design(e, train)
  d <- msgdum_position_design(b, e, "linear")
  fit <- msgdum_fit_position(d, y$y, y$trials, ridge = 0)
  pred <- msgdum_predict(fit, msgdum_position_design(msgdum_design(v, test, reference = b), v, "linear"))
  expect_equal(cv$predictions$predicted[cv$predictions$fold == "1"], pred)
  null <- .binom_dev(target$y, rep(mean(y$y), length(pred)), target$trials)
  expect_equal(cv$scores$D2[1], 1 - .binom_dev(target$y, pred, target$trials) / null)
  expect_s3_class(plot(cv), "ggplot")
  expect_error(msgdum_cv(msgdum(x, env, order = 3), folds = 8), "Too few sites")
})

test_that("biodiversity wrappers preserve exact values", {
  d <- amazon_fish
  x <- d$community[1:12, ]
  expect_equal(zeta_diversity(x, 5)$zeta, .zeta_curve(x, 5)$zeta)
  expect_equal(zeta_species(x, 3)$expected_minimum,
               .zeta_species_expected(x, 3, "relative")$expected_minimum)
  expect_equal(lczd(x)$LCZD, .lczd(x, 2)$LCZD)
  expect_equal(local_retention(x, 5)$profile, .local_retention(x, "relative", 5)$profile)
  p <- zeta_partition(x, 2:3)
  expect_equal(p$C, .zeta_curve(x, 3, "abundance")$zeta[2:3])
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

test_that("the public namespace uses canonical names and keeps advanced LCZD options", {
  exports <- getNamespaceExports("multisite")
  expect_false(any(startsWith(exports, "ugdm_")))
  expect_false(any(c("zeta_curve", "expected_species_contributions",
                     "zeta_lczd", "zeta_local_retention") %in% exports))
  expect_true(all(c("msgdum_fit_position", "zeta_species_sets", "zeta_conditional",
                    "sample_set_weights", "sample_sets_species") %in% exports))

  x <- amazon_fish$community[1:12, ]
  groups <- sample_sets(nrow(x), 2)
  expect_equal(lczd(x, type = "normalised", idx = groups)$LCZD,
               .lczd(x, 2, "normalised", groups)$LCZD)
  expect_equal(zeta_diversity(x, max_order = 4, type = "dominance", p = .6)$zeta,
               .zeta_curve(x, 4, type = "dominance", p = .6)$zeta)
})

test_that("zeta rescaling leaves retention and raw defaults unchanged", {
  x <- rbind(c(2, 1, 0), c(5, 1, 2), c(0, 3, 0))
  for (type in c("incidence", "abundance", "dominance")) {
    raw <- zeta_diversity(x, type = type)
    scaled <- zeta_diversity(x, type = type, rescale = TRUE)
    expect_equal(scaled$zeta, raw$zeta / raw$zeta[1L])
    expect_identical(scaled$retention, raw$retention)
  }
  expect_error(zeta_diversity(x, rescale = NA), "TRUE or FALSE")
  expect_error(zeta_diversity(0 * x, rescale = TRUE), "positive first-order")
})

test_that("richness normalisation averages group ratios and labels sampling", {
  x <- rbind(c(2, 1, 0), c(5, 1, 2), c(2, 0, 0))
  expected <- list(sorensen = c(mean(c(2 / 2.5, 1 / 1.5, 1 / 2)), 1 / 2),
                   simpson = c(1, 1), jaccard = c(mean(c(2 / 3, 1 / 2, 1 / 3)), 1 / 3))
  for (normalization in names(expected)) {
    out <- zeta_diversity(x, normalize = normalization)
    values <- c(1, expected[[normalization]])
    expect_equal(out$zeta, values)
    expect_equal(out$retention, c(NA_real_, values[-1] / values[-3]))
    expect_identical(attr(out, "calculation"), rep("exact", 3L))
    expect_equal(zeta_diversity(x, normalize = normalization, rescale = TRUE)$zeta, values)
  }
  sampled <- zeta_diversity(x, normalize = "jaccard", n_sets = 2L, seed = 31)
  groups <- withr::with_seed(31, sample_sets(nrow(x), 2L, n_sets = 2L))
  similarity <- apply(groups, 1L, function(idx) {
    occupancy <- colSums(x[idx, ] > 0)
    sum(occupancy == 2L) / sum(occupancy > 0)
  })
  expect_equal(sampled$zeta, c(1, mean(similarity), 1 / 3))
  expect_identical(attr(sampled, "calculation"), c("exact", "sampled", "exact"))
  expect_equal(zeta_diversity(0 * x, normalize = "simpson")$zeta, rep(NA_real_, 3L))
  expect_error(zeta_diversity(x, type = "abundance", normalize = "sorensen"), "requires")
})

test_that("no fitting function applies a penalty by default", {
  for (f in list(msgdum, msgdum_components, msgdum_fit_position, msgdum_fit_components,
                 msgdum_validate_components, msgdum_start, msgdum_budget)) {
    expect_identical(formals(f)$ridge, 0)
  }
  expect_identical(formals(msgdum_fit_position)$spread_smooth, 0)
  expect_identical(formals(msgdum_fit_position)$position_smooth, 0)
})

test_that("position is linear by default", {
  for (f in list(msgdum, msgdum_start, msgdum_budget, msgdum_sampling)) {
    expect_identical(eval(formals(f)$position)[1L], "linear")
  }
})

test_that("the abundance-occupancy plot uses the observed taxa", {
  sim <- simulate_metacommunity(30, 25, seed = 3)
  species <- zeta_species(sim$community, order = 3)
  x <- sim$community; q <- x / rowSums(x)
  expect_equal(species$occupancy, unname(colMeans(x > 0)))
  s <- which(species$occupancy > 0)[1L]
  expect_equal(species$local_abundance[s], mean(q[x[, s] > 0, s]))
  p <- plot(species, type = "occupancy", top = 4, highlight = species$species[s])
  expect_s3_class(p, "ggplot")
  expect_equal(sum(p$data$share), 1)
  expect_no_error(ggplot2::ggplot_build(p))
  expect_error(plot(species, type = "occupancy", highlight = "nothing"), "names of taxa")
  expect_error(plot(zeta_species(x, 3, type = "incidence"), type = "occupancy"), "abundance")
})
