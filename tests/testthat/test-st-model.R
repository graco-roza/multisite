cb_for <- function(scenario, seed = 1, budget = 500, ...) { s <- st_sim(seed, scenario = scenario); st_combinations(s$comm, s$pred, s$xy, q = 2, budget = budget, ...) }

test_that("formula terms select position, spread and space columns", {
  cb <- cb_for("spatial", budget = 150); cf <- function(f) names(st_model(f, cb)$coefficients)
  both <- cf(~ S1); expect_true(all(c("S1:P", "S1:S1", "S1:S2", "S1:S3", "S1:Q") %in% both)); expect_false(any(grepl("^T1", both)))
  expect_false(any(grepl(":P$|:Q$", cf(~ spread(S1)))))
  expect_false(any(grepl(":S[123]$", cf(~ position(S1)))))
  expect_true("space:space" %in% cf(~ S1))                       # supplied space is used by default
  expect_false(any(grepl("^space", cf(~ S1 + space(none)))))
  expect_setequal(unique(sub(":.*", "", cf(~ .))[!grepl("^(time|pi_|space)", cf(~ .))]), c("S1", "T1", "N1"))
  expect_error(st_model(~ nope, cb), "Not in the study")
  expect_error(st_model(~ S1:T1, cb), "Interactions")
  expect_error(st_model(~ S1 + foo(S1), cb), "Unknown term")
  expect_error(st_model(~ S1 + space(other), cb), "Unknown space")
})

test_that("space enters as spread of the right quantity", {
  s <- st_sim(6); xy <- s$xy; V <- matrix(rnorm(nrow(xy) * 4), nrow(xy), dimnames = list(rownames(xy), NULL)); D <- as.matrix(dist(xy)); proj <- xy * 1000
  cb <- st_combinations(s$comm, s$pred, space = list(ll = xy, mem = V, dm = D, pj = proj), space.type = c(ll = "lonlat", mem = "eigenvectors", dm = "distance", pj = "xy"), budget = 40)
  idx <- cb$idx; a <- cb$p$records$site[idx[, 1]]; b <- cb$p$records$site[idx[, 2]]
  spec <- function(...) .st_spec(as.formula(paste("~", paste(c(...), collapse = "+"))), cb$p$env, names(cb$space))
  col <- function(term) .st_space_cols(cb, idx, spec(term))
  expect_equal(unname(col("space(ll)")[, 1]), unname(log1p(mapply(function(x, y) zetaGDUM::coords_dist(xy[c(x, y), c("lon", "lat")], lonlat = TRUE)[1, 2], a, b))), tolerance = 1e-3)
  expect_equal(unname(col("space(dm)")[, 1]), unname(log1p(D[cbind(a, b)])), tolerance = 1e-10)
  expect_equal(unname(col("space(pj)")[, 1]), unname(log1p(sqrt(rowSums((proj[a, ] - proj[b, ])^2)))), tolerance = 1e-10)
  m <- col("space(mem, k = 3)"); expect_equal(ncol(m), 3L); expect_equal(colnames(m), paste0("space:mem", 1:3))
  expect_equal(unname(m[, 2]), unname(abs(V[a, 2] - V[b, 2])), tolerance = 1e-10)
})

test_that("a fitted model recovers which gradient drives which comparison class", {
  sp <- st_model(~ ., cb_for("spatial")); tp <- st_model(~ ., cb_for("temporal")); nl <- st_model(~ ., cb_for("null"))
  expect_gt(sp$r2[["spatial"]], .15); expect_gt(tp$r2[["temporal"]], .15); expect_lt(nl$r2[["spatial"]], .1); expect_lt(nl$r2[["mixed"]], .1)   # lag decay explains temporal pairs even without a signal
  imp <- function(m, cls) { d <- st_cv_predictor(m); d <- d[d$class == cls, ]; setNames(d$loss, d$dropped) }
  i <- imp(sp, "spatial"); expect_equal(names(which.max(i)), "S1"); expect_gt(i[["S1"]], 5 * max(i[["T1"]], i[["N1"]], 0))
  j <- imp(tp, "temporal"); expect_equal(names(which.max(j)), "T1")
})

test_that("the fitted values match a direct reconstruction and the model prints", {
  m <- st_model(~ ., cb_for("spatial", budget = 100)); cb <- m$combinations
  d <- .st_design(cb, m$spec, m$fit$basis, seq_len(nrow(cb$idx)))
  X <- .zst_linear(m$fit$fit, d$x); mu <- plogis(drop(X %*% m$fit$fit$total$coef)); mu[d$missing] <- NA
  expect_equal(unname(m$fitted), unname(mu), tolerance = 1e-10)
  expect_output(print(m), "In-sample R2")
  expect_true(all(is.finite(m$r2)))
})

test_that("lambda defaults to no penalty, accepts a tuned value, and shrinks coefficients when raised", {
  cb <- cb_for("spatial", budget = 200)
  m0 <- st_model(~ ., cb); expect_equal(m0$lambda, 0)
  big <- st_model(~ ., cb, lambda = 1); expect_lt(sum(abs(big$coefficients[grepl(":", names(big$coefficients))])), sum(abs(m0$coefficients[grepl(":", names(m0$coefficients))])))
  nu <- cb_for("null", budget = 300); expect_gt(st_model(~ ., nu, lambda = 1)$r2[["temporal"]], .4)   # lag decay (nuisance) is not shrunk
  expect_error(st_model(~ ., cb, lambda = -1), "non-negative"); expect_error(st_model(~ ., cb, lambda = c(0, 1)), "one")
  lam <- st_tune_lambda(~ ., cb, grid = c(0, .01, 1))
  expect_s3_class(lam, "st_lambda"); expect_true(lam$lambda %in% c(0, .01, 1)); expect_equal(nrow(lam$table), 3L); expect_equal(lam$table$r2[lam$table$lambda == lam$lambda], max(lam$table$r2))
  expect_equal(st_model(~ ., cb, lambda = lam)$lambda, lam$lambda); expect_output(print(lam), "Chosen ridge penalty")
  # explicit splits are used as given
  expect_equal(st_tune_lambda(~ ., cb, splits = st_split_years(cb, 3), grid = c(0, 1))$splits, 3L)
})
