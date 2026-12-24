test_that("local maps standardise each metric, order and representation separately", {
  panels <- data.frame(
    metric = c("LCZD", "LCZD", "LCZD", "Marginal loss", "LCZD", "LCZD"),
    order = c(2, 20, 2, 2, 50, 100),
    representation = c("Incidence", "Incidence", "Abundance",
                       "Incidence", "Incidence", "Incidence")
  )
  maps <- panels[rep(seq_len(nrow(panels)), each = 3), ]
  maps$value <- c(1:3, 10 * (1:3), 100 + (1:3), c(5, 6, 9),
                  0.02 + c(-1e-12, 0, NA), rep(NA_real_, 3))
  maps$x <- rep(1:3, nrow(panels))
  maps$y <- 1

  scaled <- .local_spatial_colours(maps)

  expect_identical(scaled[names(maps)], maps)
  expect_equal(scaled$spatial_z[1:12], c(rep(c(-1, 0, 1), 3), as.numeric(scale(c(5, 6, 9)))))
  expect_identical(scaled$spatial_z[13:18], c(0, 0, rep(NA_real_, 4)))
  expect_identical(scaled$annotation[13:18],
                   rep(c("No spatial variation", "No available values"), each = 3L))

  figure <- .local_spatial_plot(maps, tile_size = 1)
  built <- ggplot2::ggplot_build(figure)
  expect_identical(built$data[[1]]$fill[13:14], rep("#F4F4F4", 2L))
  expect_identical(built$data[[1]]$fill[15:18], rep("#ABAFB4", 4L))
  expect_length(figure$scales$scales, 1L)
  expect_identical(figure$scales$get_scales("fill")$labels,
                   c("Below average", "Average", "Above average"))
})

test_that("public local plots keep raw values alongside map colours", {
  community <- rbind(A = c(1, 1, 0), B = c(3, 1, 0), C = c(0, 1, 2))
  coordinates <- cbind(x = c(0, 20, 0), y = c(0, 0, 20))
  orders <- c(2, nrow(community))
  distinctiveness <- lczd(community, order = orders, coordinates = coordinates)
  marginal <- local_marginal(community, order = orders, coordinates = coordinates)

  lc_map <- plot(distinctiveness)
  m_map <- plot(marginal, type = "map")
  expect_identical(lc_map$data$value, distinctiveness$LCZD)
  expect_identical(m_map$data$value, marginal$marginal)
  expect_identical(lc_map$data$spatial_z[4:6], rep(0, 3L))
  expect_identical(lc_map$data$annotation[4:6], rep("No spatial variation", 3L))
  expect_identical(plot(marginal)$data$marginal, marginal$marginal)

  dots <- plot(lczd(community, order = orders))
  expect_identical(dots$data$LCZD, distinctiveness$LCZD)
  expect_equal(ggplot2::ggplot_build(dots)$data[[1]]$xintercept, rep(1 / 3, 2))
})

test_that("LCZD is interpolated between sites", {
  n <- 60
  xy <- withr::with_seed(1, data.frame(x = runif(n, 0, 10), y = runif(n, 0, 5)))
  sim <- simulate_metacommunity(n, 40, seed = 2)
  d <- lczd(sim$community, order = c(2, 5), coordinates = xy)
  # A west to east trend is recovered, without leaving the range of the sites.
  d$LCZD <- (1 + .1 * d$x) / n
  p <- plot(d, type = "surface")
  s <- p$data
  expect_equal(levels(s$order_label), c("Order 2", "Order 5"))
  expect_gt(cor(s$x, s$value), .95)
  z <- drop(scale(xy$x))
  expect_true(all(s$value >= min(z) & s$value <= max(z)))
  square <- data.frame(x = c(2, 6, 6, 2), y = c(1, 1, 4, 4))
  inside <- plot(d, type = "surface", outline = square)$data
  expect_true(all(inside$x >= 2 & inside$x <= 6 & inside$y >= 1 & inside$y <= 4))
  # Noise without any spatial pattern leaves a nearly flat surface.
  d$LCZD <- withr::with_seed(3, rnorm(n, 1, .1))[rep(seq_len(n), 2)] / n
  expect_lt(sd(plot(d, type = "surface")$data$value), .5)
  file <- withr::local_tempfile(fileext = ".png")
  expect_no_warning(ggplot2::ggsave(file, p, width = 6, height = 3, dpi = 40))
  expect_error(plot(lczd(sim$community), type = "surface"), "coordinates")
  expect_error(plot(d, type = "surface", outline = data.frame(a = 1)), "outline")
  # Degrees are measured on the sphere.
  globe <- .map_positions(c(0, 0), c(0, 1), TRUE)
  expect_equal(sqrt(.squared_distances(globe, globe)[1, 2]), 111.19, tolerance = 1e-3)
})
