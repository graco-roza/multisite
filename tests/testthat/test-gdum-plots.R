test_that("GDUM transformations reproduce the fitted environmental design", {
  sim <- simulate_metacommunity(35, 40, seed = 12)
  community <- cbind(sim$comm, persistent = 1)
  env <- data.frame(TP = seq(-2, 1, length.out = 35),
                    TN = seq(5, 10, length.out = 35)[order(sim$env$env2)])
  for (position in c("linear", "nonlinear")) {
    model <- msgdum(community, env, order = 3, n_sets = 250, coordinates = sim$coords,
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
        expect_true(all(is.na(c(pos$lower, pos$upper))))
      } else {
        site_values <- pos$contribution[rank(env[[p]])]
        group_mean <- rowMeans(matrix(site_values[d$idx], nrow(d$idx)))
        pos_columns <- a$pos[3L * (j - 1L) + seq_len(3L)]
        expect_equal(group_mean, drop(a$X[, pos_columns] %*% beta[pos_columns]),
                     tolerance = 1e-12)
      }
    }
    expect_s3_class(plot(model, type = "gdum"), "patchwork")
    expect_s3_class(plot(model, type = "effects"), "ggplot")
  }
})

test_that("GDUM comparisons share scales and use only supplied intervals", {
  sim <- simulate_metacommunity(35, 40, seed = 14)
  community <- cbind(sim$comm, persistent = 1)
  models <- lapply(2:3, function(k) {
    msgdum(community, sim$env, order = k, n_sets = 250, position = "linear", seed = 14)
  })
  first <- msgdum_effects(models[[1L]])$position
  intervals <- transform(first, lower = estimate - .1, upper = estimate + .1)
  figure <- plot(models[[1L]], type = "gdum", compare = models[2L],
                 position_intervals = intervals)
  forest <- ggplot2::ggplot_build(figure[[1L]])
  expect_length(forest$layout$panel_scales_x, 1L)
  expect_equal(nrow(forest$data[[2L]]), nrow(intervals))
  expect_equal(forest$data[[2L]]$x, intervals$lower)
  spread <- ggplot2::ggplot_build(figure[[2L]][[1L]])
  expect_length(spread$layout$panel_scales_x, 1L)
  expect_length(spread$layout$panel_scales_y, 1L)
  expect_error(plot(models[[1L]], type = "gdum", compare = models[1L]), "distinct orders")
})
