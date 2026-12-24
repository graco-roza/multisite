test_that("streaming raw and projected searches match exact full-space queries", {
  withr::local_seed(123L)
  p <- 17L
  reference <- matrix(rnorm(300 * p), ncol = p)
  sampled <- matrix(rnorm(20000 * p), ncol = p)
  loading <- matrix(rnorm(3 * p), 3L)
  clusters <- matrix(rnorm(20000 * 3), 20000L) %*% loading +
    matrix(rnorm(20000 * p, sd = .1), ncol = p)
  clustered_ref <- rbind(clusters[1:150, ], clusters[151:300, ] + 4)
  # Boundary points, duplicates, constant axes and a rank-deficient pool.
  boundary <- matrix(0, 30, p)
  boundary[, 1L] <- c(.25 * sqrt(p), .25 * sqrt(p) + 1e-10,
                       .25 * sqrt(p) - 1e-10, rep(0, 27L))
  origin <- matrix(0, 100, p)
  for (case in list(list(reference, sampled), list(clustered_ref, clusters),
                   list(boundary, origin))) {
    ref <- case[[1L]]
    x <- case[[2L]]
    tol <- .25
    baseline <- RANN::nn2(x, ref, k = 1L, eps = 0)$nn.dists[, 1L] / sqrt(p)
    batches <- split(seq_len(nrow(x)), ceiling(seq_len(nrow(x)) / 1000))
    best <- rep(Inf, nrow(ref))
    covered <- rep(FALSE, nrow(ref))
    state <- NULL
    for (i in batches) {
      batch <- x[i, , drop = FALSE]
      best <- pmin(best, .coverage_nearest(batch, ref))
      covered <- .coverage_binary_update(ref, batch, covered, tol)
      state <- .coverage_nearest_update(ref, batch, state)
    }
    expect_equal(best, baseline, tolerance = 1e-10)
    expect_equal(state$best, baseline, tolerance = 1e-10)
    expect_identical(covered, baseline <= tol)
    for (q in c(3L, 5L, 8L)) {
      projection <- .coverage_projection(ref, q)
      index <- coverage_reference_index_cpp(ref, .coverage_project(ref, projection))
      for (i in batches) {
        batch <- x[i, , drop = FALSE]
        hit <- coverage_projected_update_cpp(index, batch, .coverage_project(batch, projection), tol)
      }
      expect_identical(hit, baseline <= tol)
    }
  }
  expect_true(any(covered) && any(!covered))
})

test_that("bitmap-ranked streams are reproducible and never repeat ranks", {
  n <- 1055L
  k <- 3L
  draw <- function(sizes) withr::with_seed(123L, {
    sampler <- coverage_sampler_cpp(n, k, lchoose(n, k))
    on.exit(coverage_close_cpp(sampler))
    do.call(rbind, lapply(sizes, function(size) coverage_draw_cpp(sampler, size)))
  })
  one <- draw(40000L)
  expect_identical(one, draw(c(329L, 1001L, 38670L)))
  expect_equal(anyDuplicated(one, MARGIN = 1L), 0L)
  expect_true(all(one[, 1L] < one[, 2L] & one[, 2L] < one[, 3L]))
  expect_true(all(colMeans(one) > c(245, 505, 770) & colMeans(one) < c(280, 550, 820)))
})

test_that("batched transformed audits retain fitted rank, condition and distances", {
  n <- 30L
  withr::local_seed(123L)
  env <- matrix(rnorm(n * 4), n, dimnames = list(NULL, paste0("x", 1:4)))
  groups <- coverage_reference_cpp(n, 3L, 2000L)
  audit <- coverage_reference_cpp(n, 3L, 100L)
  geo <- as.matrix(dist(matrix(rnorm(n * 2), n)))
  start <- msgdum_design(env, groups, geo, dist_range = .pair_distance_range(geo))
  X <- .coverage_fit_matrix(msgdum_position_design(start, env, "nonlinear"))
  Y <- .coverage_fit_matrix(msgdum_position_design(msgdum_design(env, audit, geo, reference = start),
                                                    env, "nonlinear"))
  result <- .coverage_regression(env, groups, audit, geo, .25, "nonlinear", batch_cells = 4000L)
  expect_equal(result$columns, ncol(X))
  expect_equal(result$rank, qr(X)$rank)
  expect_equal(result$condition, kappa(X, exact = TRUE), tolerance = 1e-10)
  expect_equal(result$audit, .coverage_metrics(.coverage_nearest(X[, -1L], Y[, -1L]), .25),
               tolerance = 1e-10)
})
