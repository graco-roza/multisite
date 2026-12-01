test_that("st_partition splits the explained R2 by comparison class", {
  s <- st_sim(1, scenario = "spatial"); cb <- st_combinations(s$comm, s$pred, s$xy, q = 2, budget = 150)
  m <- st_model(~ S1 + T1, cb); p <- st_partition(m)
  expect_s3_class(p, "st_partition"); expect_setequal(rownames(p$wide), m$groups); expect_setequal(colnames(p$wide), levels(droplevels(cb$class)))
  expect_equal(unname(colSums(p$wide)), unname(p$R2["full", ] - p$R2["nuisance", ]), tolerance = 1e-8)
  expect_output(print(p), "Shapley")
})
