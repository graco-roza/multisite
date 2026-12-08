test_that("the package preserves the frozen manuscript calculations", {
  expected <- readRDS(test_path("fixtures", "frozen-1ddbdb8.rds"))
  observed <- frozen_results("multisite")
  expect_named(observed, names(expected))
  for (result in names(expected)) {
    expect_equal(observed[[result]], expected[[result]], tolerance = 1e-7,
                 info = result)
  }
})
