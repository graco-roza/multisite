abund_sim <- function(seed = 1, scenario = "spatial") {
  s <- st_sim(seed, scenario = scenario); set.seed(seed + 100); X <- as.matrix(s$comm[, -(1:2)])
  s$comm[, -(1:2)] <- X * (1L + matrix(rpois(length(X), 3), nrow(X))); s
}

test_that("every response matches its definition and the MS-GDUM response", {
  s <- abund_sim(1); M <- as.matrix(s$comm[, -(1:2)])
  for (r in c("total", "turnover", "nestedness", "relative", "bray_curtis", "balanced", "gradient")) {
    cb <- st_combinations(s$comm, s$pred, s$xy, response = r, budget = 60, seed = 4)
    comp <- ugdm_response(M, cb$idx, r)
    expect_equal(cb$y, ifelse(comp$keep, comp$y, NA_real_), info = r); expect_equal(cb$response, r)
    expect_true(all(cb$y >= 0 & cb$y <= 1, na.rm = TRUE), info = r)
  }
  i <- st_combinations(s$comm, s$pred, s$xy, response = "bray_curtis", budget = 60, seed = 4)$idx; a <- M[i[, 1], ]; b <- M[i[, 2], ]
  expect_equal(st_combinations(s$comm, s$pred, s$xy, response = "bray_curtis", budget = 60, seed = 4)$y, 1 - rowSums(pmin(a, b)) / rowMeans(cbind(rowSums(a), rowSums(b))), tolerance = 1e-10)
  pa <- a / rowSums(a); pb <- b / rowSums(b)
  expect_equal(st_combinations(s$comm, s$pred, s$xy, response = "relative", budget = 60, seed = 4)$y, 1 - rowSums(pmin(pa, pb)), tolerance = 1e-10)
})

test_that("abundance responses need counts, warn on 0/1 tables and reject negative values", {
  s <- st_sim(2)
  expect_warning(st_combinations(s$comm, s$pred, s$xy, response = "relative", budget = 30), "0/1")
  expect_silent(st_combinations(s$comm, s$pred, s$xy, response = "total", budget = 30))
  bad <- s$comm; bad$sp1[1] <- -1; expect_error(st_combinations(bad, s$pred, s$xy), "non-negative")
  expect_error(st_combinations(s$comm, s$pred, s$xy, response = "nope"), "arg")
  expect_output(print(st_combinations(abund_sim(2)$comm, s$pred, s$xy, response = "relative", budget = 30)), "response = relative")
})

test_that("the model, tuning, CV, bootstrap and plots run on abundance responses and recover the driver", {
  s <- abund_sim(3); cb <- st_combinations(s$comm, s$pred, s$xy, response = "relative", budget = 500)
  m <- st_model(~ ., cb); expect_gt(m$r2[["spatial"]], .15)
  d <- st_cv_predictor(m); d <- d[d$class == "spatial", ]; expect_equal(d$dropped[which.max(d$loss)], "S1")
  expect_s3_class(st_tune_lambda(~ ., cb, grid = c(0, .01)), "st_lambda")
  expect_s3_class(st_cv_blocks(m), "st_cv")
  b <- st_bootstrap(m, 5); p <- tempfile(fileext = ".png"); grDevices::png(p); on.exit({ grDevices::dev.off(); unlink(p) }); expect_silent(st_plot(m, boot = b))
})
