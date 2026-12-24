test_that("a distance matrix must be finite and match the site domain", {
  env <- data.frame(pH = 1:6)
  idx <- sample_sets(6, 2)
  expect_error(msgdum_design(env, idx, dist_matrix = 1:6), "sites-by-sites")
  expect_error(msgdum_design(env, idx, dist_matrix = matrix(0, 6, 5)), "sites-by-sites")
  expect_error(msgdum_design(env, idx, dist_matrix = matrix(Inf, 6, 6)), "finite numeric")
  distance <- dist(seq_len(6))
  expect_equal(msgdum_design(env, idx, dist_matrix = distance)$Xdist,
               msgdum_design(env, idx, dist_matrix = as.matrix(distance))$Xdist)
})

test_that("set summaries reject indices outside the native matrix domain", {
  x <- matrix(1, nrow = 4, ncol = 3)
  expect_error(zeta_sets(x, matrix(c(1, 5), 1)), "valid integer site")
  expect_error(zeta_sets(x, matrix(c(1, NA_real_), 1)), "valid integer site")
  expect_error(zeta_sets(x, matrix(c(1, 2.5), 1)), "valid integer site")
  expect_equal(zeta_sets(x, matrix(1:4, ncol = 1))$shared, rep(3, 4))
})
