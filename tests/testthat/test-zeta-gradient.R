niche_sites <- function(n = 90, seed = 1) withr::with_seed(seed, {
  x <- stats::runif(n, 0, 6)
  optimum <- stats::runif(80, -2, 8)
  mean <- outer(x, optimum, function(x, o) 30 * exp(-(x - o)^2 / 2))
  list(community = matrix(stats::rpois(length(mean), mean), n), environment = data.frame(gradient = x, noise = stats::rnorm(n)))
})

test_that("components close and match a direct calculation for all pairs", {
  s <- niche_sites()
  g <- zeta_gradient(s$community, s$environment, order = 2, predictors = "gradient", bins = 4)
  wide <- stats::reshape(as.data.frame(g)[c("difference", "component", "estimate")], direction = "wide",
                         idvar = "difference", timevar = "component")
  expect_equal(wide$estimate.shared + wide$estimate.occupancy + wide$estimate.heterogeneity, rep(1, 4))
  expect_equal(wide$estimate.heterogeneity_share, wide$estimate.heterogeneity / (1 - wide$estimate.shared))
  idx <- t(utils::combn(90, 2))
  d <- abs(diff(t(matrix(drop(scale(s$environment$gradient))[as.vector(idx)], ncol = 2))))[1, ]
  r <- msgdum_component_response(s$community, idx)
  top <- stats::quantile(d, .99, names = FALSE)
  first <- d < min(d) + (top - min(d)) / 4
  expect_equal(g$estimate[g$component == "occupancy"][1], mean(r[first, "occupancy"]))
  expect_equal(g$n_groups[1], sum(first))
  expect_true(all(g$lower <= g$estimate & g$estimate <= g$upper))
})

test_that("niches move dissimilarity from abundance to occupancy at every order", {
  s <- niche_sites()
  g <- zeta_gradient(s$community, s$environment, order = c(2, 4, 8), predictors = c("gradient", "noise"),
                     n_sets = 4000, seed = 2)
  h <- g[g$component == "heterogeneity_share", ]
  change <- function(v) vapply(split(h[h$predictor == v, ], h$order[h$predictor == v]),
                               function(z) z$estimate[nrow(z)] - z$estimate[1], 0)
  expect_true(all(change("gradient") < -.3))
  expect_true(all(abs(change("noise")) < .2))
  expect_identical(g, zeta_gradient(s$community, s$environment, order = c(2, 4, 8),
                                    predictors = c("gradient", "noise"), n_sets = 4000, seed = 2))
})

test_that("groups contain distinct sites and tied predictors are accepted", {
  z <- matrix(rep(c(0, 0, 0, 1, 2), 8))
  idx <- withr::with_seed(1, .gradient_sets(z, 5L, 500L))
  expect_true(all(apply(idx, 1, anyDuplicated) == 0))
  expect_setequal(as.vector(idx), 1:40)
})

test_that("gradient plots have letters and no explanatory text", {
  s <- niche_sites(50)
  g <- zeta_gradient(s$community, s$environment, order = 2:3, n_sets = 1500, seed = 1)
  p <- plot(g)
  expect_s3_class(p, "ggplot")
  expect_null(p$labels$caption)
  expect_true(any(vapply(p$layers, function(l) "letter" %in% names(l$data), logical(1))))
  expect_no_error(ggplot2::ggplot_build(plot(g, type = "share")))
  expect_no_error(ggplot2::ggplot_build(plot(g[g$order == 2, ])))
  expect_error(zeta_gradient(s$community, s$environment, predictors = "missing"), "names of columns")
  expect_error(zeta_gradient(s$community, transform(s$environment, noise = 1)), "vary")
})
