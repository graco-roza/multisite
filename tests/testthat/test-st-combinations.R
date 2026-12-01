test_that("combinations are classified correctly and the dissimilarity is the incidence dissimilarity", {
  s <- st_sim(1); cb <- st_combinations(s$comm, s$pred, s$xy, q = 2, budget = 120, seed = 3)
  expect_s3_class(cb, "st_combinations")
  expect_equal(as.vector(table(cb$class)), rep(120L, 3))
  key <- st_key <- cb$p$records; i <- cb$idx
  same_site <- key$site[i[, 1]] == key$site[i[, 2]]; same_time <- key$time[i[, 1]] == key$time[i[, 2]]
  expect_true(all(!same_site[cb$class == "spatial"] & same_time[cb$class == "spatial"]))
  expect_true(all(same_site[cb$class == "temporal"] & !same_time[cb$class == "temporal"]))
  expect_true(all(!same_site[cb$class == "mixed"] & !same_time[cb$class == "mixed"]))
  X <- cb$p$x > 0; brute <- vapply(seq_len(nrow(i)), function(r) { a <- X[i[r, 1], ]; b <- X[i[r, 2], ]; 1 - sum(a & b) / mean(c(sum(a), sum(b))) }, 0)
  expect_equal(cb$y, brute, tolerance = 1e-10)
  expect_true(all(cb$y >= 0 & cb$y <= 1))
})

test_that("the draw is reproducible and the order is respected", {
  s <- st_sim(2); a <- st_combinations(s$comm, s$pred, s$xy, q = 3, budget = 50, seed = 5); b <- st_combinations(s$comm, s$pred, s$xy, q = 3, budget = 50, seed = 5)
  expect_equal(a$idx, b$idx); expect_equal(ncol(a$idx), 3L)
  expect_false(isTRUE(all.equal(a$idx, st_combinations(s$comm, s$pred, s$xy, q = 3, budget = 50, seed = 6)$idx)))
})

test_that("predictors are matched by site and time, not by row order", {
  s <- st_sim(3); shuffled <- s$pred[sample(nrow(s$pred)), ]
  a <- st_combinations(s$comm, s$pred, s$xy, budget = 40); b <- st_combinations(s$comm, shuffled, s$xy, budget = 40)
  expect_equal(a$p$env, b$p$env)
  expect_error(st_combinations(s$comm, transform(s$pred, site = "zz"), s$xy), "No site-dates")
  expect_error(st_combinations(s$comm[, -1]), "site")
  bad <- s$comm; bad$sp1 <- as.character(bad$sp1); expect_error(st_combinations(bad), "numeric")
})

test_that("space tables are validated and aligned according to space.type", {
  s <- st_sim(4); xy <- s$xy
  cb <- function(...) st_combinations(s$comm, s$pred, budget = 30, ...)
  expect_equal(cb(space = xy)$space$space$type, "lonlat")                     # default
  expect_equal(colnames(cb(space = xy[, c("lat", "lon")])$space$space$x), c("lat", "lon"))
  expect_error(cb(space = setNames(xy, c("a", "b"))), "lon and lat")
  bad <- xy; bad$lat <- bad$lat * 1e5; expect_error(cb(space = bad), "not valid lonlat")
  expect_error(cb(space = bad[-1, ]), "no rows for sites")
  same <- xy; same$lon <- 1; same$lat <- 1; expect_error(cb(space = same), "same coordinates")
  expect_silent(cb(space = bad, space.type = "xy"))
  expect_error(cb(space = xy, space.type = "nonsense"), "space.type")
  expect_error(cb(space = list(xy), space.type = "lonlat"), "named")
  expect_error(cb(space = list(none = xy)), "reserved")
  V <- matrix(rnorm(nrow(xy) * 3), nrow(xy), dimnames = list(rownames(xy), NULL))
  o <- cb(space = list(g = xy, mem = V[sample(nrow(V)), ]), space.type = c(g = "lonlat", mem = "eigenvectors"))
  expect_equal(rownames(o$space$mem$x), o$p$sites); expect_s3_class(o, "st_combinations")
  expect_warning(cb(space = xy, space.type = "eigenvectors"), "lonlat")
  D <- as.matrix(dist(xy)); expect_error(cb(space = D[, 1:5], space.type = "distance"), "column names")
  expect_equal(cb(space = D, space.type = "distance")$space$space$type, "distance")
})

test_that("empty communities are dropped with a warning and print works", {
  s <- st_sim(5); s$comm[1, -(1:2)] <- 0
  expect_warning(cb <- st_combinations(s$comm, s$pred, s$xy, budget = 30), "empty")
  expect_output(print(cb), "st_combinations")
})
