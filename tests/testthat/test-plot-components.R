effects_fixture <- function(model = "additive", geo = FALSE, k = 3L) {
  set.seed(7)
  n <- 40L
  env <- data.frame(phosphorus = rnorm(n), water = rnorm(n, 5, 2))
  x <- cbind(1, matrix(rpois(n * 9, 1), n))
  idx <- sample_sets(n, k, 400)
  xy <- if (geo) cbind(runif(n, 0, 10), runif(n, 0, 10))
  d <- ugdm_component_design(env, idx, model, coordinates = xy)
  y <- ugdm_component_response(x, idx)
  list(d = d, y = y, fit = ugdm_fit_components(d, y), n = n, idx = idx)
}

with_png <- function(code) {
  f <- tempfile(fileext = ".png"); grDevices::png(f); on.exit({ grDevices::dev.off(); unlink(f) })
  force(code)
}

test_that("spread curves are GDM-style: start at zero, never decrease, end at the sum of coefficients", {
  a <- effects_fixture()
  e <- ugdm_component_effects(a$fit)
  expect_s3_class(e, "ugdm_component_effects")
  for (v in unique(e$spread$predictor)) {
    s <- e$spread[e$spread$predictor == v, ]
    expect_equal(s$value[1L], 0, tolerance = 1e-8)
    expect_true(all(diff(s$value) >= -1e-10))
    expect_equal(s$value[nrow(s)], s$total[1L], tolerance = 1e-6)
    expect_true(s$total[1L] >= 0)
  }
  b <- drop(a$fit$transform %*% a$fit$fits$total$coef)
  expect_equal(sum(e$spread$total[!duplicated(e$spread$predictor)]), sum(b[2:7]), tolerance = 1e-8)
})

test_that("position effects are zero-spread contrasts of the fitted linear predictor", {
  a <- effects_fixture()
  e <- ugdm_component_effects(a$fit, contrast = 1)
  expect_setequal(paste(e$position$predictor, e$position$position),
    c("phosphorus low", "phosphorus high", "water low", "water high"))
  # compare with a direct prediction on identical-site pairs
  cen <- a$fit$reference$environment_basis$center; sc <- a$fit$reference$environment_basis$scale
  k <- a$fit$order
  env <- data.frame(phosphorus = rep(c(cen[1], cen[1] + sc[1]), each = k), water = rep(cen[2], 2 * k))
  d <- ugdm_component_design(env, rbind(seq_len(k), k + seq_len(k)), reference = a$fit)
  eta <- drop(zetaGDUM:::.component_prediction_matrix(a$fit, d) %*% a$fit$fits$total$coef)
  expect_equal(e$position$value[e$position$predictor == "phosphorus" & e$position$position == "high"], eta[2] - eta[1],
               tolerance = 1e-8)
})

test_that("draws add refits and the median is used for the plot", {
  a <- effects_fixture()
  draws <- lapply(1:5, function(r) {
    set.seed(r); w <- rexp(a$n); w <- a$n * w / sum(w)
    ugdm_fit_components(a$d, a$y, sampling_weights = Reduce(`*`, lapply(seq_len(ncol(a$idx)), function(j) w[a$idx[, j]])))
  })
  e <- ugdm_component_effects(a$fit, draws = draws)
  expect_equal(sort(unique(e$spread$draw)), 0:5)
  expect_equal(e$n_draws, 5L)
  expect_silent(with_png(r <- ugdm_plot_components(a$fit, draws = draws)))
  expect_s3_class(r, "ugdm_component_effects")
  expect_error(ugdm_component_effects(a$fit, draws = a$fit), "list")
  expect_error(ugdm_component_effects(a$fit, draws = list(effects_fixture("spread_only")$fit)), "same design")
})

test_that("which selects the panels and unsupported requests fail clearly", {
  a <- effects_fixture()
  expect_silent(with_png(ugdm_plot_components(a$fit)))
  expect_silent(with_png(ugdm_plot_components(a$fit, which = "spread")))
  expect_silent(with_png(ugdm_plot_components(a$fit, which = "position")))
  expect_silent(with_png(plot(a$fit, predictors = "water")))
  expect_error(ugdm_plot_components(a$fit, which = "other"))
  expect_error(ugdm_component_effects(a$fit, component = "nonexistent"), "component")
  expect_error(ugdm_component_effects(a$fit, predictors = "nope"), "Unknown predictor")
  s <- effects_fixture("spread_only")
  e <- ugdm_component_effects(s$fit)
  expect_null(e$position)
  expect_silent(with_png(ugdm_plot_components(s$fit)))
  expect_error(ugdm_plot_components(s$fit, which = "position"), "no position")
})

test_that("the heterogeneity share and the independent architecture are available", {
  a <- effects_fixture()
  expect_silent(with_png(ugdm_plot_components(a$fit, component = "share")))
  g <- ugdm_fit_components(a$d, a$y, "independent")
  expect_true(all(c("occupancy", "heterogeneity") %in% names(g$fits)))
  expect_silent(with_png(ugdm_plot_components(g, component = "heterogeneity")))
})

test_that("geographic distance is optional and layout can be left to the user", {
  a <- effects_fixture(geo = TRUE)
  e <- ugdm_component_effects(a$fit, distance = TRUE)
  expect_true("geographic_distance" %in% e$spread$predictor)
  expect_false("geographic_distance" %in% ugdm_component_effects(a$fit)$spread$predictor)
  expect_silent(with_png(ugdm_plot_components(a$fit, distance = TRUE)))
  with_png({
    graphics::par(mfrow = c(2L, 2L))
    ugdm_plot_components(a$fit, layout = FALSE)
    expect_equal(graphics::par("mfrow"), c(2L, 2L))
  })
})

test_that("print and summary report the set-up, the deviance explained and the effect sizes", {
  a <- effects_fixture()
  expect_output(print(a$fit), "Component MS-GDUM fit")
  expect_output(print(a$fit), "converged: yes")
  s <- summary(a$fit)
  expect_s3_class(s, "summary.ugdm_component_fit")
  expect_equal(s$setup$n_sets, nrow(a$idx))
  expect_equal(s$deviance$part, names(a$fit$fits))
  expect_equal(s$deviance$explained, 1 - s$deviance$deviance / s$deviance$null_deviance)
  e <- ugdm_component_effects(a$fit)
  expect_equal(s$effects$predictor, a$fit$vars)
  expect_equal(s$effects$spread, e$spread$total[!duplicated(e$spread$predictor)])
  expect_equal(s$effects$position_high, e$position$value[e$position$position == "high"])
  expect_true(all(s$effects$spread >= 0))
  expect_output(print(s), "Deviance explained")
  expect_output(print(s), "spread")
})

test_that("summary with draws gives medians and intervals, and spread_only has no position columns", {
  a <- effects_fixture()
  draws <- lapply(1:6, function(r) {
    set.seed(r); w <- rexp(a$n); w <- a$n * w / sum(w)
    ugdm_fit_components(a$d, a$y, sampling_weights = Reduce(`*`, lapply(seq_len(ncol(a$idx)), function(j) w[a$idx[, j]])))
  })
  s <- summary(a$fit, draws = draws, level = .9)
  expect_true(all(c("spread_lower", "spread_upper", "position_high_lower", "position_high_upper") %in% names(s$effects)))
  expect_true(all(s$effects$spread_lower <= s$effects$spread & s$effects$spread <= s$effects$spread_upper))
  expect_equal(s$setup$n_draws, 6L)
  expect_output(print(s), "90% interval over 6 draws")
  sp <- summary(effects_fixture("spread_only")$fit)
  expect_false(any(grepl("position", names(sp$effects))))
  expect_error(summary(a$fit, level = 2), "level")
  g <- effects_fixture(geo = TRUE)
  expect_true("geographic_distance" %in% summary(g$fit)$effects$predictor)
})
