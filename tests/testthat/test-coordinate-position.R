coord_fixture <- function(n = 50L, k = 3L, M = 400L, seed = 5, lonlat = FALSE) {
  set.seed(seed)
  xy <- if (lonlat) cbind(runif(n, -75, -35), runif(n, -30, 5)) else cbind(runif(n, 0, 100), runif(n, 0, 100))
  env <- data.frame(noise = rnorm(n))
  # composition follows the northing only
  northing <- if (lonlat) xy[, 2] else xy[, 2]
  opt <- runif(40, min(northing) - 5, max(northing) + 5)
  lambda <- sapply(opt, function(o) exp(-(northing - o)^2 / (2 * (diff(range(northing)) / 6)^2)))
  x <- matrix(rpois(n * 40, 6 * lambda), n); x[rowSums(x) == 0, 1L] <- 1
  idx <- sample_sets(n, k, M)
  list(n = n, xy = xy, env = env, x = x, idx = idx, y = ugdm_component_response(x, idx))
}

test_that("coordinates add easting and northing predictors by default and can be switched off", {
  a <- coord_fixture()
  d <- ugdm_component_design(a$env, a$idx, coordinates = a$xy)
  expect_equal(d$vars, c("noise", "easting", "northing"))
  expect_true(!is.null(d$reference$dist_basis))
  d0 <- ugdm_component_design(a$env, a$idx, coordinates = a$xy, coordinate_position = FALSE)
  expect_equal(d0$vars, "noise")
  expect_null(d0$reference$coordinate_position)
  expect_null(ugdm_component_design(a$env, a$idx)$reference$coordinate_position)
  expect_error(ugdm_component_design(cbind(a$env, easting = 1), a$idx, coordinates = a$xy), "easting")
  expect_error(ugdm_component_design(a$env, a$idx, coordinates = a$xy, coordinate_position = NA), "TRUE or FALSE")
  # planar coordinates are used as given: the position of a set is the mean of its sites' coordinates
  expect_equal(unname(d$raw_position[, "easting"]), unname(rowMeans(matrix(a$xy[a$idx, 1L], nrow(a$idx)))))
  expect_equal(unname(d$raw_position[, "northing"]), unname(rowMeans(matrix(a$xy[a$idx, 2L], nrow(a$idx)))))
})

test_that("the projection of longitude and latitude is exact from its centre and is reused by evaluation designs", {
  xy <- cbind(c(-60, -50, -70, -45, -62), c(-10, 0, -20, -5, -14))
  cp <- zetaGDUM:::.coordinate_position(xy, TRUE)
  expect_equal(names(cp$values), c("easting", "northing"))
  centre <- cp$spec$centre
  pt <- zetaGDUM:::.azimuthal_equidistant(rbind(centre, c(centre[[1L]] + 10, centre[[2L]] + 5)), centre)
  expect_equal(unname(pt[1L, ]), c(0, 0), tolerance = 1e-8)
  gc <- zetaGDUM:::coords_dist(rbind(centre, c(centre[[1L]] + 10, centre[[2L]] + 5)), TRUE)[1L, 2L]
  expect_equal(sqrt(sum(pt[2L, ]^2)), gc, tolerance = 1e-6)
  # the same centre is reused for new sites; a mismatched coordinate system is refused
  b <- coord_fixture(lonlat = TRUE)
  d <- ugdm_component_design(b$env, b$idx, coordinates = b$xy, lonlat = TRUE)
  fit <- ugdm_fit_components(d, b$y)
  nd <- ugdm_component_design(b$env, sample_sets(b$n, 3L, 30L), coordinates = b$xy, lonlat = TRUE, reference = fit)
  expect_equal(nd$vars, fit$vars)
  expect_true(all(is.finite(as.matrix(ugdm_predict_components(fit, nd)))))
  expect_error(ugdm_component_design(b$env, b$idx, coordinates = b$xy, reference = fit), "coordinate system")
})

test_that("an evaluation design follows the reference's coordinate choice and predictions run", {
  a <- coord_fixture()
  fit <- ugdm_fit_components(ugdm_component_design(a$env, a$idx, coordinates = a$xy), a$y)
  new <- ugdm_component_design(a$env, sample_sets(a$n, 3L, 25L), coordinates = a$xy, reference = fit)
  expect_equal(new$vars, fit$vars)
  expect_equal(nrow(ugdm_predict_components(fit, new)), 25L)
  fit0 <- ugdm_fit_components(ugdm_component_design(a$env, a$idx, coordinates = a$xy, coordinate_position = FALSE), a$y)
  new0 <- ugdm_component_design(a$env, sample_sets(a$n, 3L, 25L), coordinates = a$xy, reference = fit0)
  expect_equal(new0$vars, "noise")
})

test_that("coordinate position shows up in summary, plots and importance, and finds a latitudinal gradient that distance alone would absorb", {
  a <- coord_fixture(n = 60L, M = 600L)
  both <- ugdm_component_design(a$env, a$idx, coordinates = a$xy)
  only <- ugdm_component_design(a$env, a$idx, coordinates = a$xy, coordinate_position = FALSE)
  f_both <- ugdm_fit_components(both, a$y, bootstrap = 4L, seed = 1)
  f_only <- ugdm_fit_components(only, a$y)
  expect_true(all(c("easting", "northing", "geographic_distance") %in% summary(f_both)$effects$predictor))
  expect_silent(with_png(ugdm_plot_components(f_both, distance = TRUE)))
  im <- ugdm_component_importance(f_both, both, a$y, evaluation = both, evaluation_response = a$y, seed = 1)$predictor
  im <- im[im$response == "total", ]
  share <- stats::setNames(im$relative, im$predictor)
  expect_gt(share[["northing"]], share[["easting"]])
  expect_gt(share[["northing"]], share[["geographic_distance"]])
  d2 <- function(f) summary(f)$deviance$explained[1L]
  expect_gt(d2(f_both), d2(f_only))
})

test_that("a saved fit can be used in a fresh session without splines2 loaded", {
  a <- coord_fixture()
  fit <- ugdm_fit_components(ugdm_component_design(a$env, a$idx, coordinates = a$xy), a$y)
  f <- tempfile(fileext = ".rds"); saveRDS(fit, f); on.exit(unlink(f))
  code <- sprintf('suppressMessages(library(zetaGDUM)); fit <- readRDS("%s"); e <- ugdm_component_effects(fit); cat("OK", nrow(e$spread))', f)
  out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(code)), stdout = TRUE, stderr = TRUE,
    env = paste0("R_LIBS=", paste(.libPaths(), collapse = .Platform$path.sep))))
  expect_true(any(grepl("^OK", out)), info = paste(out, collapse = "\n"))
})
