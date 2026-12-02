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

test_that("the Bayesian bootstrap is built into the fit and weights the sites, not the combinations", {
  a <- effects_fixture()
  b <- ugdm_fit_components(a$d, a$y, bootstrap = 6L, seed = 11)
  expect_length(b$draws, 6L)
  expect_equal(b$bootstrap$draws, 6L)
  expect_equal(dim(b$bootstrap$site_weights), c(a$n, 6L))
  expect_equal(colMeans(b$bootstrap$site_weights), rep(1, 6), tolerance = 1e-12)
  # each draw's set weight is the product of its sites' weights (up to the max-scaling used by the fit)
  sw <- set_weights(b$bootstrap$site_weights[, 2L], a$idx)
  expect_equal(b$draws[[2L]]$weights, sw / max(sw), tolerance = 1e-12)
  expect_equal(b$draws[[2L]]$fits$total$coef, ugdm_fit_components(a$d, a$y, sampling_weights = sw)$fits$total$coef, tolerance = 1e-8)
  expect_true(all(b$bootstrap$ess <= nrow(a$idx)) && all(b$bootstrap$ess > 0))
  expect_true(all(vapply(b$draws, inherits, logical(1L), "ugdm_component_fit")))
  # reproducible, and identical to the point fit when no bootstrap is requested
  b2 <- ugdm_fit_components(a$d, a$y, bootstrap = 6L, seed = 11)
  expect_equal(b$bootstrap$site_weights, b2$bootstrap$site_weights)
  expect_equal(b$fits$total$coef, a$fit$fits$total$coef)
  expect_null(a$fit$draws)
  # user-supplied (paired) site weights are used as given
  W <- site_weights(a$n, 4L, seed = 3)
  p <- ugdm_fit_components(a$d, a$y, wsite = W)
  expect_equal(p$bootstrap$site_weights, W)
  expect_error(ugdm_fit_components(a$d, a$y, wsite = W[-1L, ]), "one row per site")
  expect_error(ugdm_fit_components(a$d, a$y, bootstrap = -1), "non-negative")
})

test_that("effects, summary and plots use the fit's own draws unless told otherwise", {
  a <- effects_fixture()
  b <- ugdm_fit_components(a$d, a$y, bootstrap = 5L, seed = 2)
  e <- ugdm_component_effects(b)
  expect_equal(e$n_draws, 5L)
  expect_equal(ugdm_component_effects(b, draws = FALSE)$n_draws, 0L)
  s <- summary(b)
  expect_equal(s$setup$n_draws, 5L)
  expect_true("spread_lower" %in% names(s$effects))
  expect_output(print(s), "5 of 5 converged")
  expect_equal(summary(b, draws = FALSE)$setup$n_draws, 0L)
  expect_silent(with_png(r <- ugdm_plot_components(b)))
  expect_equal(r$n_draws, 5L)
  pc <- function(w, idx) apply(matrix(w[idx], nrow(idx)), 1, prod)
  expect_equal(set_weights(site_weights(a$n, 1L, seed = 1)[, 1L], a$idx), pc(site_weights(a$n, 1L, seed = 1)[, 1L], a$idx))
})

test_that("failed bootstrap draws are reported and identified so that models can be paired", {
  a <- effects_fixture()
  W <- site_weights(a$n, 5L, seed = 4)
  W[, 2L] <- 0                                   # a degenerate draw: no site has any weight
  expect_warning(b <- ugdm_fit_components(a$d, a$y, wsite = W), "failed")
  expect_false(2L %in% b$bootstrap$draw)
  expect_equal(b$bootstrap$draw, setdiff(1:5, 2L))
  expect_equal(ncol(b$bootstrap$site_weights), length(b$draws))
})
