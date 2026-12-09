test_that("the EPA lake data preserve the primary manuscript pool and site alignment", {
  examples <- new.env(parent = emptyenv())
  utils::data("epa_lakes", package = "multisite", envir = examples)
  lakes <- examples$epa_lakes

  expect_named(lakes, c("community", "environment", "coordinates", "predictors"))
  expect_identical(dim(lakes$community), c(1077L, 558L))
  expect_identical(rownames(lakes$community), rownames(lakes$environment))
  expect_identical(rownames(lakes$community), rownames(lakes$coordinates))
  expect_identical(rownames(lakes$community), rownames(lakes$predictors))
  expect_named(lakes$environment, c("TP", "TN", "Chla"))
  expect_named(lakes$coordinates, c("longitude", "latitude"))
  expect_false(anyDuplicated(rownames(lakes$community)) > 0L)
  expect_true(all(lakes$community >= 0 & lakes$community == trunc(lakes$community)))
  expect_true(all(rowSums(lakes$community) > 0 & rowSums(lakes$environment > 0) == 3L))
  expect_true(all(colSums(lakes$community) > 0))
  expect_true(all(lakes$coordinates$longitude < 0 & lakes$coordinates$latitude > 0))
  expect_equal(median(rowSums(lakes$community)), 504)
  expect_equal(mean(rowSums(lakes$community > 0)), 38.338904363974)
  expect_equal(median(lakes$environment$TP), 32.67125)
})

test_that("the EPA lake predictors keep their documented columns and ranges", {
  examples <- new.env(parent = emptyenv())
  utils::data("epa_lakes", package = "multisite", envir = examples)
  x <- examples$epa_lakes$predictors

  expect_named(x, c("pH", "conductivity", "ANC", "DOC", "colour", "turbidity",
                    "lake_area", "lake_depth", "elevation", "watershed_area",
                    "agriculture", "urban", "forest", "wetland",
                    "air_temperature", "precipitation", "ecoregion"))
  expect_s3_class(x$ecoregion, "factor")
  expect_length(levels(x$ecoregion), 9L)
  expect_false(anyNA(x$ecoregion) || anyNA(x$lake_area) || anyNA(x$elevation))
  expect_identical(sum(stats::complete.cases(x)), 1050L)
  expect_true(all(x$pH > 0 & x$pH < 14, na.rm = TRUE))
  land <- unlist(x[c("agriculture", "urban", "forest", "wetland")])
  expect_true(all(land >= 0 & land <= 100.001, na.rm = TRUE))
  expect_true(all(x$lake_area > 0))
  expect_equal(median(x$pH, na.rm = TRUE), 8.15)
})
