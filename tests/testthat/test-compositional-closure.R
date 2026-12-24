test_that("the shared partition checks closure before correcting boundary drift", {
  close <- multisite:::.close_composition
  expect_equal(close(0.5, 0, 0.5 + 2e-15), cbind(C = 0.5, O = 0, H = 0.5))
  expect_error(close(0.6, 0.2, 0.3), "fails closure")
  expect_error(close(0.5, -1e-8, 0.50000001), "invalid components")
  expect_error(close(0.5, NA_real_, 0.5), "invalid components")
})

test_that("the partition distinguishes occupancy and abundance heterogeneity", {
  different_taxa <- rbind(c(50, 50, 0), c(50, 0, 50))
  different_abundances <- rbind(c(75, 25, 0), c(25, 75, 0))
  expect_identical(as.numeric(zeta_partition(different_taxa)[c("C", "O", "H")]), c(.5, .5, 0))
  expect_identical(as.numeric(zeta_partition(different_abundances)[c("C", "O", "H")]), c(.5, 0, .5))
})
