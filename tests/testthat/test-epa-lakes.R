test_that("the EPA lake data preserve the primary manuscript pool and site alignment", {
  examples <- new.env(parent = emptyenv())
  utils::data("epa_lakes", package = "multisite", envir = examples)
  lakes <- examples$epa_lakes

  expect_named(lakes, c("community", "environment", "coordinates"))
  expect_identical(dim(lakes$community), c(1077L, 558L))
  expect_identical(rownames(lakes$community), rownames(lakes$environment))
  expect_identical(rownames(lakes$community), rownames(lakes$coordinates))
  expect_identical(names(lakes$environment)[1:3], c("TP", "TN", "Chla"))
  expect_named(lakes$coordinates, c("longitude", "latitude"))
  expect_false(anyDuplicated(rownames(lakes$community)) > 0L)
  expect_true(all(lakes$community >= 0 & lakes$community == trunc(lakes$community)))
  expect_true(all(rowSums(lakes$community) > 0 & rowSums(lakes$environment[1:3] > 0) == 3L))
  expect_true(all(colSums(lakes$community) > 0))
  expect_true(all(lakes$coordinates$longitude < 0 & lakes$coordinates$latitude > 0))
  expect_equal(median(rowSums(lakes$community)), 504)
  expect_equal(mean(rowSums(lakes$community > 0)), 38.338904363974)
  expect_equal(median(lakes$environment$TP), 32.67125)
})

test_that("the EPA lake predictors keep their documented columns and ranges", {
  examples <- new.env(parent = emptyenv())
  utils::data("epa_lakes", package = "multisite", envir = examples)
  x <- examples$epa_lakes$environment
  ecoregion <- x$ecoregion

  expect_named(x, c("TP", "TN", "Chla", "pH", "conductivity", "ANC", "DOC", "colour", "turbidity",
                    "calcium", "chloride", "sulfate", "silica",
                    "lake_area", "lake_depth", "elevation", "watershed_area",
                    "agriculture", "urban", "forest", "wetland",
                    "air_temperature", "precipitation", "ecoregion"))
  expect_true(all(vapply(x[names(x) != "ecoregion"], is.numeric, logical(1))))
  expect_s3_class(ecoregion, "factor")
  expect_length(levels(ecoregion), 9L)
  expect_false(anyNA(ecoregion) || anyNA(x$lake_area) || anyNA(x$elevation))
  expect_identical(sum(stats::complete.cases(x)), 1032L)
  expect_true(all(x$pH > 0 & x$pH < 14, na.rm = TRUE))
  land <- unlist(x[c("agriculture", "urban", "forest", "wetland")])
  expect_true(all(land >= 0 & land <= 100.001, na.rm = TRUE))
  expect_true(all(x$lake_area > 0))
  expect_equal(median(x$pH, na.rm = TRUE), 8.15)
})
