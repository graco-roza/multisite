test_that("GDUM transformations reproduce the fitted environmental design", {
  sim <- simulate_metacommunity(35, 40, seed = 12)
  community <- cbind(sim$community, persistent = 1)
  env <- data.frame(TP = seq(-2, 1, length.out = 35),
                    TN = seq(5, 10, length.out = 35)[order(sim$environment$env2)])
  for (position in c("linear", "nonlinear")) {
    model <- msgdum(community, env, order = 3, n_sets = 250, coordinates = sim$coordinates,
                    geographic = TRUE, position = position, seed = 12)
    d <- model$training$design
    a <- .position_layout(d, TRUE)
    beta <- model$engine$coef
    effects <- msgdum_effects(model, n_grid = nrow(env))
    expect_identical(effects$linear, position == "linear")
    for (j in seq_along(env)) {
      p <- names(env)[j]
      curve <- effects$spread[effects$spread$predictor == p, ]
      spline <- d$basis$splines[[j]]
      z <- (curve$gradient - d$basis$center[[p]]) / d$basis$scale[[p]]
      B <- stats::predict(spline, z)[, seq_len(3L), drop = FALSE]
      spread_columns <- a$dir[3L * (j - 1L) + seq_len(3L)]
      expected <- drop(sweep(B, 2L, B[1L, ], "-") %*% beta[spread_columns])
      expect_equal(curve$transformation, expected, tolerance = 1e-12)
      expect_equal(range(curve$gradient), range(env[[p]]))
      expect_equal(curve$transformation[1L], 0)
      expect_true(all(diff(curve$transformation) >= -1e-12))
      expect_equal(tail(curve$transformation, 1L), unname(sum(beta[spread_columns])))

      site_values <- curve$transformation[rank(env[[p]])]
      differences <- apply(d$idx, 1L, function(i) {
        mean(abs(utils::combn(site_values[i], 2L, diff)))
      })
      expect_equal(differences, drop(a$X[, spread_columns] %*% beta[spread_columns]),
                   tolerance = 1e-12)

      pos <- effects$position[effects$position$predictor == p, ]
      if (effects$linear) {
        expect_equal(pos$estimate, unname(beta[a$pos[j]]))
        expect_true(pos$lower < pos$estimate && pos$estimate < pos$upper)
      } else {
        site_values <- pos$contribution[rank(env[[p]])]
        group_mean <- rowMeans(matrix(site_values[d$idx], nrow(d$idx)))
        pos_columns <- a$pos[3L * (j - 1L) + seq_len(3L)]
        expect_equal(group_mean, drop(a$X[, pos_columns] %*% beta[pos_columns]),
                     tolerance = 1e-12)
      }
    }
    # Geographic distance has the curve that its basis gives to each group.
    geo <- effects$spread[effects$spread$predictor == "Geographic distance", ]
    expect_true(all(diff(geo$transformation) >= -1e-12))
    fine <- msgdum_effects(model, n_grid = 5000)$spread
    fine <- fine[fine$predictor == "Geographic distance", ]
    distance <- site_distances(sim$coordinates)
    group <- apply(d$idx, 1L, function(i) mean(distance[i, i][upper.tri(diag(3))]))
    expect_equal(stats::approx(fine$gradient, fine$transformation, group)$y,
                 drop(a$X[, 8:10] %*% beta[8:10]), tolerance = 1e-5)
    figure <- plot(model, overlay = FALSE)
    expect_s3_class(figure, "patchwork")
    curves <- figure[[2L]]
    expect_identical(vapply(1:3, function(j) curves[[j]]$labels$x, ""), c("TP", "TN", "Geographic distance"))
    expect_identical(curves[[1L]]$labels$y, "Partial ecological distance")
    named <- plot(model, overlay = FALSE, gradient_units = c(TP = "log10 TP"), predictor_labels = c(TN = "Nitrogen"))[[2L]]
    expect_identical(c(named[[1L]]$labels$x, named[[2L]]$labels$x), c("log10 TP", "Nitrogen"))
    expect_s3_class(plot(model, type = "effects"), "ggplot")
    if (position == "nonlinear") {
      expect_error(plot(model, overlay = TRUE), "linear position")
    } else {
      # One panel of curves, a forest plot and geographic distance.
      together <- plot(model, predictor_labels = c(TN = "Nitrogen"))
      expect_length(together$patches$plots, 2L)
      curve <- together[[1L]]$data
      expect_setequal(curve$predictor, c("TP", "TN"))
      expect_equal(curve$z[curve$predictor == "TP"][c(1, 200)], range(scale(env$TP)))
      # Dots lie on the fitted curve at the site values, also with ties.
      dots <- ggplot2::layer_data(together[[1L]], 3L)
      expect_equal(nrow(dots), 70L)
      expect_equal(sort(dots$x[dots$group == 2L]), sort(drop(scale(env$TP))), ignore_attr = TRUE)
      tied <- env
      tied$TP <- pmax(tied$TP, -.5)
      z <- plot(msgdum(community, tied, n_sets = 250, seed = 12))[[1L]]$data
      expect_equal(range(z$z[z$predictor == "TP"]), range(scale(tied$TP)))
      expect_equal(together[[2L]]$data$estimate, effects$position$estimate)
      file <- withr::local_tempfile(fileext = ".png")
      expect_no_warning(ggplot2::ggsave(file, together, width = 10, height = 4, dpi = 40))
    }
  }
})

test_that("GDUM comparisons share scales and use only supplied intervals", {
  sim <- simulate_metacommunity(35, 40, seed = 14)
  community <- cbind(sim$community, persistent = 1)
  models <- lapply(2:3, function(k) {
    msgdum(community, sim$environment, order = k, n_sets = 250, position = "linear", seed = 14)
  })
  first <- msgdum_effects(models[[1L]])$position
  intervals <- transform(first, lower = estimate - .1, upper = estimate + .1)
  rows <- plot(models[[1L]], compare = models[2L])
  expect_length(rows$patches$plots, 3L)
  expect_match(rows[[3L]]$labels$title, "Order 3")
  figure <- plot(models[[1L]], type = "gdum", compare = models[2L],
                 position_intervals = intervals, overlay = FALSE)
  forest <- ggplot2::ggplot_build(figure[[1L]])
  expect_length(forest$layout$panel_scales_x, 1L)
  expect_setequal(round(stats::na.omit(forest$data[[2L]]$ymin), 10), round(intervals$lower, 10))
  spread <- ggplot2::ggplot_build(figure[[2L]][[1L]])
  expect_length(spread$layout$panel_scales_x, 1L)
  expect_length(spread$layout$panel_scales_y, 1L)
  expect_error(plot(models[[1L]], type = "gdum", compare = models[1L]), "distinct orders")
})

test_that("standardised effects can be compared between orders", {
  sim <- simulate_metacommunity(35, 40, seed = 12)
  env <- sim$environment[1:2]
  effect_columns <- c("estimate", "contribution", "transformation", "lower", "upper")
  for (fit in list(msgdum, msgdum_components)) for (position in c("linear", "nonlinear")) {
    models <- fit(sim$community, env, order = 2:3, n_sets = 250, position = position, seed = 12)
    raw <- msgdum_effects(models)
    standard <- msgdum_effects(models, standardise = TRUE)
    expect_identical(standard$rug, raw$rug)
    for (k in 2:3) {
      training <- models[[as.character(k)]]$training
      y <- as.matrix(training$response)[, 1L]
      dissimilarity <- sum(y * training$weights) / sum(training$weights)
      for (frame in c("position", "spread", "magnitude")) {
        sites <- if (frame == "position") k else k - 1
        rows <- raw[[frame]]$order == k
        for (column in intersect(effect_columns, names(raw[[frame]]))) {
          expect_equal(standard[[frame]][[column]][rows], raw[[frame]][[column]][rows] * dissimilarity / sites)
        }
      }
    }
  }
  models <- msgdum(sim$community, env, order = 2:3, n_sets = 250, seed = 12)
  figure <- plot(models, standardise = TRUE)
  ranges <- lapply(c(1L, 3L), function(j) ggplot2::ggplot_build(figure[[j]])$layout$panel_params[[1L]]$y.range)
  expect_equal(ranges[[1L]], ranges[[2L]])
  ranges <- lapply(c(2L, 4L), function(j) ggplot2::ggplot_build(figure[[j]])$layout$panel_params[[1L]]$x.range)
  expect_equal(ranges[[1L]], ranges[[2L]])
  expect_no_error(ggplot2::ggplot_build(plot(models, standardise = TRUE, overlay = FALSE)[[1L]]))
  for (p in list(figure, plot(models, overlay = FALSE))) {
    expect_null(p$patches$annotation$caption)
  }
  expect_identical(figure$patches$annotation$tag_levels, "A")
  expect_identical(vapply(1:4, function(j) c(figure[[j]]$labels$title, "")[1L], ""), c("Order 2", "", "Order 3", ""))
  intervals <- data.frame(predictor = names(env), order = 2L, lower = -1, upper = 1)
  expect_error(plot(models, position_intervals = intervals, standardise = TRUE), "uncertainty")
})
