test_that("the example data runs through the whole workflow and the true drivers are recovered", {
  data(st_example, package = "zetaGDUM", envir = environment())
  expect_named(st_example, c("community", "predictors", "space"))
  cb <- st_combinations(st_example$community, st_example$predictors, st_example$space, time = "year", q = 2, budget = 300)
  expect_s3_class(cb, "st_combinations")
  m <- st_model(~ ., cb); expect_true(all(is.finite(m$r2)))
  d <- st_cv_predictor(m); d <- d[d$class == "overall", ]; l <- setNames(d$loss, d$dropped)
  expect_gt(min(l[["temperature"]], l[["nutrients"]]), 5 * max(abs(l[["transparency"]]), 1e-3))   # transparency has no effect in the simulation
})
