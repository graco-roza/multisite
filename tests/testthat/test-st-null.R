nu_fixture <- function(scenario = "temporal", seed = 1, n = 30, times = 8) { s <- st_sim(seed, scenario = scenario, n = n, times = times); st_transitions(s$comm, s$pred, s$xy, interval = c(1, 2, 3, 4, 5, 6, 7), budget = 60, seed = 3) }

test_that("null draws keep the combinations and the exact decomposition identity", {
  tr <- nu_fixture(); for (type in c("permute_dates", "stationary")) { set.seed(5); z <- zetaGDUM:::.st_null_transitions(tr, type)
    expect_identical(z$a, tr$a); expect_identical(z$b, tr$b); expect_equal(rowSums(z$phi), unname(z$endpoints[, "D1"] - z$endpoints[, "D0"]), tolerance = 1e-10, info = type)
    expect_false(isTRUE(all.equal(z$phi, tr$phi))); expect_true(all(z$phi[, "LH"] <= 1e-12 & z$phi[, "LD"] >= -1e-12)) }
})

test_that("permuting dates within sites keeps each site's set of communities and removes temporal order", {
  tr <- nu_fixture(); set.seed(2); z <- zetaGDUM:::.st_null_transitions(tr, "permute_dates"); site <- tr$p$records$site
  key <- function(x, i) sort(apply(x[i, , drop = FALSE] + 0, 1, paste, collapse = ""))
  for (s in unique(site)[1:5]) { i <- which(site == s); expect_equal(key(z$p$x, i), key(tr$p$x, i)) }
  expect_identical(z$p$env, tr$p$env)                                              # the environment keeps its original date
})

test_that("the stationary null holds site frequencies and has the gross change of sampling alone", {
  tr <- nu_fixture("null"); nu <- st_null(tr, "stationary", B = 30, seed = 1); expect_s3_class(nu, "st_null"); expect_equal(nu$B, 30L)
  e <- nu$envelope; expect_true(all(c("quantity", "observed", "null_mean", "null_lower", "null_upper", "position", "inside") %in% names(e)))
  expect_gt(e$null_mean[e$quantity == "A"], 0.05); expect_lt(abs(e$null_mean[e$quantity == "N"]), 0.05)
})

test_that("a real temporal signal falls outside the date-permutation envelope and an order-free system does not", {
  sig <- st_null(nu_fixture("temporal", n = 40, times = 10), "permute_dates", B = 40, seed = 1)$envelope; a <- function(e, q) e[e$quantity == q, ]
  expect_gt(a(sig, "A_lag_slope")$observed, a(sig, "A_lag_slope")$null_upper)                      # more change with lag than order-free reshuffling gives
  s <- st_sim(5, scenario = "temporal", n = 40, times = 10); set.seed(9); for (i in split(seq_len(nrow(s$comm)), s$comm$site)) s$comm[i, -(1:2)] <- s$comm[sample(i), -(1:2)]     # destroy the order in the data itself
  free <- st_null(st_transitions(s$comm, s$pred, s$xy, interval = c(1, 2, 3, 4, 5, 6, 7), budget = 60, seed = 3), "permute_dates", B = 40, seed = 1)$envelope
  expect_gt(a(free, "A_lag_slope")$position, .02); expect_lt(a(free, "A_lag_slope")$position, .98)
})

test_that("null draws are reproducible, can refit the model, and print and plot", {
  tr <- nu_fixture(n = 24, times = 6); a <- st_null(tr, "permute_dates", B = 6, seed = 4); b <- st_null(tr, "permute_dates", B = 6, seed = 4); expect_equal(a$draws, b$draws)
  m <- st_null(tr, "permute_dates", B = 4, formula = ~ T1 + N1, seed = 2); expect_true(all(c("D2_env", "G_env", "prop_cancel") %in% names(m$draws))); expect_true("D2_env" %in% m$envelope$quantity)
  expect_output(print(a), "null envelope"); p <- tempfile(fileext = ".png"); grDevices::png(p); on.exit({ grDevices::dev.off(); unlink(p) }); expect_silent(plot(a))
  ab <- st_transitions(st_sim(3, n = 20, times = 5)$comm, st_sim(3, n = 20, times = 5)$pred, interval = c(1, 2, 3, 4), budget = 30); expect_error(st_null(ab, "stationary", B = 2), NA)
  abund <- st_sim(3, n = 20, times = 5); abund$comm[, -(1:2)] <- abund$comm[, -(1:2)] * 3L; tab <- st_transitions(abund$comm, abund$pred, interval = c(1, 2), budget = 30, metric = "relative"); expect_error(st_null(tab, "stationary", B = 2), "incidence"); expect_s3_class(st_null(tab, "permute_dates", B = 2), "st_null")
})
