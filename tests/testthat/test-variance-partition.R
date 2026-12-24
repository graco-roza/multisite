test_that("the variance partition matches a direct calculation", {
  sim <- simulate_metacommunity(35, 40, seed = 12)
  model <- msgdum(sim$community, sim$environment, order = 3, n_sets = 400, sampling = "species", seed = 3)
  p <- msgdum_variance_partition(model)
  X <- .position_layout(model$training$design, FALSE)$X
  b <- model$engine$coef
  w <- .model_weights(nrow(X), model$training$trials, sampling_weights = model$training$weights)
  v <- vapply(names(sim$environment), function(n) {
    k <- grep(paste0("^", n, "(_|$)"), names(b))
    drop(b[k] %*% stats::cov.wt(X[, k], w / sum(w), method = "ML")$cov %*% b[k])
  }, 0)
  expect_equal(p$predictors$share, unname(v / sum(v)))
  expect_equal(sum(p$predictors$R2), model$engine$D2)
  expect_output(print(p), "Explained deviance")
  expect_s3_class(plot(p), "ggplot")
  effects <- msgdum_effects(model)
  expect_equal(effects$magnitude$estimate[1], sum(b[2:4]))
  expect_equal(effects$magnitude$estimate, unname(vapply(split(effects$spread$transformation, effects$spread$predictor), max, 0)))
})

test_that("the variance partition covers linear position and geography", {
  sim <- simulate_metacommunity(35, 40, seed = 12)
  xy <- withr::with_seed(1, data.frame(x = runif(35), y = runif(35)))
  model <- msgdum(sim$community, sim$environment, order = 3, n_sets = 400, seed = 3, position = "linear",
                  coordinates = xy, geographic = TRUE)
  p <- msgdum_variance_partition(model)
  expect_identical(p$predictors$predictor, c(names(sim$environment), "Geographic distance"))
  expect_equal(sum(p$predictors$R2), model$engine$D2)
  spread <- msgdum_components(sim$community, sim$environment, order = 3, n_sets = 200, seed = 1, model = "spread_only")
  expect_error(msgdum_variance_partition(spread), "additive")
})

test_that("bootstrap draws carry their own partition", {
  sim <- simulate_metacommunity(35, 40, seed = 12)
  model <- msgdum(sim$community, sim$environment, order = 3, n_sets = 400, seed = 3)
  boot <- msgdum_bootstrap(model, draws = 12, cores = 1, seed = 4)
  p <- msgdum_variance_partition(model, boot)
  one <- boot$results[["3"]]
  expect_equal(rowSums(p$draws), one$partition[one$converged, "D2"])
  expect_equal(p$larger[1, 2] + p$larger[2, 1], 1)
  expect_true(all(p$predictors$lower <= p$predictors$upper))
  # Recalculate the first draw from its stored site weights and seed.
  idx <- sample_sets_weighted(boot$site_weights[, 1], 3, n_sets = 400, seed = boot$group_seeds[1])
  d <- .gdum_prepare_position(sim$environment, idx, NULL, model$training$base[c("environment_basis", "dist_basis", "dist_range")], "linear")$design
  eta <- drop(.position_layout(d, FALSE)$X %*% one$coefficients[1, ])
  expect_equal(unname(one$partition[1, "total"]), mean((eta - mean(eta))^2), tolerance = 1e-8)
  expect_output(print(p), "bootstrap draws")
  expect_s3_class(plot(p), "ggplot")
  other <- msgdum(sim$community, sim$environment, order = 3, n_sets = 400, seed = 5)
  expect_error(msgdum_variance_partition(other, boot), "belong")
  boot$results[["3"]]$partition <- NULL
  expect_error(msgdum_variance_partition(model, boot), "Repeat")
})

test_that("component models are partitioned for the total and both parts", {
  sim <- simulate_metacommunity(35, 40, seed = 12)
  fit <- function(...) msgdum_components(sim$community, sim$environment, order = 3, n_sets = 400, seed = 3, ...)
  model <- fit()
  p <- msgdum_variance_partition(model)
  parts <- c("total", "occupancy", "heterogeneity")
  expect_identical(p$predictors$component, rep(parts, each = ncol(sim$environment)))
  expect_equal(tapply(p$predictors$R2, p$predictors$component, sum)[parts], p$D2, ignore_attr = TRUE)
  # The total has the equation of msgdum(), with either position.
  total <- msgdum_variance_partition(msgdum(sim$community, sim$environment, order = 3, n_sets = 400, seed = 3))
  expect_equal(p$predictors$R2[p$predictors$component == "total"], total$predictors$R2, tolerance = 1e-6)
  expect_equal(p$D2[["total"]], total$D2, tolerance = 1e-8)
  curved <- msgdum_variance_partition(fit(position = "nonlinear"))
  plain <- msgdum(sim$community, sim$environment, order = 3, n_sets = 400, seed = 3, position = "nonlinear")
  expect_equal(curved$predictors$R2[curved$predictors$component == "total"],
               msgdum_variance_partition(plain)$predictors$R2, tolerance = 1e-6)
  # The parts have the equations of the independent model.
  independent <- fit(architecture = "independent")
  expect_equal(p, msgdum_variance_partition(independent), tolerance = 1e-6)
  expect_equal(unname(p$D2[["occupancy"]]),
               .msgdum_scores(independent$training, predict(independent))$D2[2], tolerance = 1e-8)
  expect_output(print(p), "heterogeneity")
  expect_s3_class(plot(p), "ggplot")
})

test_that("component models are bootstrapped with the draws of msgdum()", {
  sim <- simulate_metacommunity(35, 40, seed = 12)
  xy <- withr::with_seed(1, data.frame(x = runif(35), y = runif(35)))
  args <- list(sim$community, sim$environment, order = 2:3, n_sets = 400, seed = 3, coordinates = xy, geographic = TRUE)
  models <- do.call(msgdum_components, args)
  boot <- msgdum_bootstrap(models, draws = 6, cores = 1, seed = 4)
  expect_equal(boot, msgdum_bootstrap(models, draws = 6, cores = 2, seed = 4))
  total <- do.call(msgdum, args)
  other <- msgdum_bootstrap(total, draws = 6, cores = 1, seed = 4)
  expect_identical(boot$group_seeds, other$group_seeds)
  p <- msgdum_variance_partition(models, uncertainty = boot)
  q <- msgdum_variance_partition(total, uncertainty = other)
  for (k in c("2", "3")) {
    result <- boot$results[[k]]
    expect_true(all(result$converged))
    use <- startsWith(colnames(result$coefficients), "total:")
    expect_equal(result$coefficients[, use], other$results[[k]]$coefficients, tolerance = 1e-4, ignore_attr = TRUE)
    expect_true(any(startsWith(colnames(result$coefficients), "share:")))
    expect_equal(p[[k]]$draws$total, q[[k]]$draws, tolerance = 1e-4)
    d <- p[[k]]$predictors
    expect_true(all(d$lower <= d$upper))
    expect_equal(rowSums(p[[k]]$draws$occupancy), result$partition[, "occupancy|D2"], ignore_attr = TRUE)
    # The first draw follows from its stored site weights and seed.
    idx <- sample_sets_weighted(boot$site_weights[, 1], as.integer(k), n_sets = 400, seed = boot$group_seeds[1])
    design <- msgdum_component_design(sim$environment, idx, coordinates = xy, reference = models[[k]]$engine)
    refit <- msgdum_fit_components(design, msgdum_component_response(sim$community, idx), "independent")
    D2 <- .component_assessment(msgdum_component_response(sim$community, idx), msgdum_predict_components(refit, design),
      colMeans(unclass(msgdum_component_response(sim$community, idx))), rep(1, nrow(idx)))$D2
    expect_equal(unname(result$partition[1, c("total|D2", "occupancy|D2", "heterogeneity|D2")]), D2, tolerance = 1e-6)
  }
  expect_output(print(boot), "msgdum_effects")
  expect_output(print(p), "Order 3")
  expect_s3_class(plot(p), "ggplot")
  expect_equal(nrow(summary(p)), 2L * 3L * 3L)
  expect_error(msgdum_bootstrap(list(models[[1L]], total[[2L]]), draws = 2), "same site data")
  expect_error(msgdum_variance_partition(total[["2"]], boot), "belong")
})

test_that("repeated pairs are combined in large component bootstraps", {
  sim <- simulate_metacommunity(150, 40, seed = 12)
  model <- msgdum_components(sim$community, sim$environment, n_sets = 10000L, seed = 12)
  boot <- msgdum_bootstrap(model, draws = 2L, cores = 1L)
  idx <- withr::with_seed(boot$group_seeds[1L], cps_sets_dp_cpp(boot$site_weights[, 1L], 2L, 10000L))
  design <- msgdum_component_design(sim$environment, idx, reference = model$engine)
  full <- msgdum_fit_components(design, msgdum_component_response(sim$community, idx))
  expect_equal(unname(boot$results[["2"]]$coefficients[1L, ]),
               c(full$fits$total$coef, full$fits$share$coef), tolerance = 1e-4, ignore_attr = TRUE)
})

test_that("partitions and component effects are plotted across orders for any predictors", {
  sim <- simulate_metacommunity(40, 40, seed = 5)
  environment <- setNames(sim$environment, paste("var", seq_along(sim$environment)))
  xy <- withr::with_seed(1, data.frame(x = runif(40), y = runif(40)))
  args <- list(sim$community, environment, order = c(2, 4), n_sets = 400, seed = 3, coordinates = xy, geographic = TRUE)
  total <- do.call(msgdum, args)
  models <- do.call(msgdum_components, args)
  boot <- msgdum_bootstrap(models, draws = 8, cores = 1, seed = 4)
  other <- msgdum_bootstrap(total, draws = 8, cores = 1, seed = 4)
  expect_equal(msgdum_effects(models, uncertainty = boot), msgdum_effects(total, uncertainty = other), tolerance = 1e-3)
  labels <- c("var 1" = "First")
  for (fitted in list(models, total)) {
    plain <- msgdum_variance_partition(fitted)
    full <- msgdum_variance_partition(fitted, uncertainty = if (is.null(fitted[[1]]$settings$architecture)) other else boot)
    for (p in list(plain, full)) for (type in c("predictors", "orders", "shares")) {
      file <- withr::local_tempfile(fileext = ".png")
      expect_no_warning(ggplot2::ggsave(file, plot(p, type = type, predictor_labels = labels), width = 7, height = 5, dpi = 40))
    }
  }
  p <- msgdum_variance_partition(models, uncertainty = boot)
  # Every column of the heatmap adds up to 100% and matches the summary.
  figure <- plot(p, type = "shares", predictor_labels = labels)
  d <- figure$data
  expect_true("First" %in% d$predictor)
  expect_equal(unname(c(tapply(d$share, d$column, sum))), rep(1, 6))
  expect_equal(d$share, summary(p)$share)
  expect_equal(d$share * d$D2, d$R2, ignore_attr = TRUE)
  shown <- ggplot2::ggplot_build(figure)$layout$panel_params[[2L]]$x$get_labels()
  expect_equal(as.vector(shown), sprintf("%d\n%.2f", c(2L, 4L), c(p[["2"]]$D2[["occupancy"]], p[["4"]]$D2[["occupancy"]])))
  for (figure in list(plot(models, uncertainty = boot, predictor_labels = labels), plot(models), plot(models[["2"]]))) {
    file <- withr::local_tempfile(fileext = ".png")
    expect_no_warning(ggplot2::ggsave(file, figure, width = 9, height = 7, dpi = 40))
  }
})
