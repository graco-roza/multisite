rand_comm <- function(n = 12, S = 30, seed = 1, counts = FALSE) { set.seed(seed); x <- matrix(rbinom(n * S, 1, .35), n); if (counts) x <- x * matrix(1L + rpois(n * S, 3), n); x[rowSums(x) == 0, 1] <- 1; x }

test_that("the four parts add up exactly to the change in dissimilarity, with the right signs, for every metric and order", {
  for (metric in c("incidence", "relative", "absolute")) for (q in 2:4) {
    x <- rand_comm(14, 30, seed = q, counts = metric != "incidence"); set.seed(q)
    before <- t(replicate(60, sample(14, q))); after <- t(replicate(60, sample(14, q)))
    # same sites at two dates: rows of `before` and `after` must be distinct communities, so use two copies of the data
    X <- rbind(x, rand_comm(14, 30, seed = 100 + q, counts = metric != "incidence")); after <- before + 14L
    z <- zetaGDUM:::.zst_account(X, before, after, metric); phi <- z$four
    expect_equal(rowSums(phi), unname(z$endpoint[, "D1"] - z$endpoint[, "D0"]), tolerance = 1e-10, info = paste(metric, q))
    expect_true(all(phi[, 1] <= 1e-12 & phi[, 3] <= 1e-12 & phi[, 2] >= -1e-12 & phi[, 4] >= -1e-12), info = paste(metric, q))
  }
})

test_that("the incidence parts match a species-by-species brute force", {
  X <- rbind(rand_comm(14, 40, seed = 5), rand_comm(14, 40, seed = 6)); set.seed(7)
  for (q in 2:3) {
    before <- t(replicate(40, sample(14, q))); after <- before + 14L; z <- zetaGDUM:::.zst_account(X, before, after, "incidence")
    brute <- t(vapply(seq_len(nrow(before)), function(r) {
      b <- X[before[r, ], , drop = FALSE]; a <- X[after[r, ], , drop = FALSE]; a0 <- mean(rowSums(b)); a1 <- mean(rowSums(a)); Z0 <- sum(colSums(b) == q)
      l <- colSums(b == 1 & a == 0); g <- colSums(b == 0 & a == 1); um <- colSums(b) == q & colSums(a) < q; up <- colSums(b) < q & colSums(a) == q
      ls <- (a0 * um - Z0 * l / q) / (a0 * a1); gs <- (Z0 * g / q - a0 * up) / (a0 * a1)
      c(sum(ls[ls < 0]), sum(ls[ls > 0]), sum(gs[gs < 0]), sum(gs[gs > 0])) }, numeric(4)))
    expect_equal(unname(z$four), unname(brute), tolerance = 1e-10, info = paste("q", q))
  }
})

test_that("losses of shared species differentiate and gains of shared species homogenise, in a hand-made example", {
  x <- rbind(c(1, 1, 1, 0, 0), c(1, 1, 0, 1, 0),   # before: two sites sharing species 1-2
             c(1, 1, 1, 0, 0), c(1, 1, 0, 1, 0))   # after: identical -> no change
  z <- zetaGDUM:::.zst_account(x, matrix(1:2, 1), matrix(3:4, 1), "incidence"); expect_equal(as.numeric(z$four), rep(0, 4))
  y <- rbind(c(1, 1, 1, 0), c(1, 1, 0, 1), c(1, 0, 1, 0), c(1, 0, 0, 1))                  # shared species 2 is lost from both sites: sites become more different
  z <- zetaGDUM:::.zst_account(y, matrix(1:2, 1), matrix(3:4, 1), "incidence"); colnames(z$four) <- c("LH", "LD", "GH", "GD")
  expect_gt(z$four[1, "LD"], 0); expect_equal(unname(z$four[1, "LH"] + z$four[1, "GH"] + z$four[1, "GD"]), 0); expect_gt(z$endpoint[1, "D1"], z$endpoint[1, "D0"])
})

test_that("transitions compare the same sites at two dates, with the requested intervals", {
  s <- st_sim(1, n = 30, times = 8)
  tr <- st_transitions(s$comm, s$pred, s$xy, interval = 1, budget = 40, seed = 2); expect_s3_class(tr, "st_transitions")
  expect_true(all(tr$rows$lag == 1)); expect_equal(length(unique(tr$rows$period)), 7L)
  site <- tr$p$records$site; expect_true(all(site[tr$a[, 1]] == site[tr$b[, 1]] & site[tr$a[, 2]] == site[tr$b[, 2]]))     # same sites at both dates
  expect_true(all(tr$p$records$time[tr$b[, 1]] - tr$p$records$time[tr$a[, 1]] == tr$rows$lag))
  expect_true(all(table(tr$rows$period) <= 40)); expect_equal(unname(tr$phi), unname(tr$phi))
  a <- st_transitions(s$comm, s$pred, s$xy, interval = 3, budget = 20, seed = 2); expect_true(all(a$rows$lag == 3)); expect_equal(length(unique(a$rows$period)), 5L)
  adj <- st_transitions(s$comm, s$pred, s$xy, budget = 20); expect_equal(length(unique(adj$rows$period)), 7L)
  lg <- st_transitions(s$comm, s$pred, s$xy, interval = "longest", budget = 20); expect_equal(unique(lg$rows$lag), 7); expect_equal(length(unique(lg$rows$period)), 1L)
  expect_equal(st_transitions(s$comm, s$pred, s$xy, interval = 1, budget = 40, seed = 2)$a, tr$a)                  # reproducible
  expect_error(st_transitions(s$comm, s$pred, s$xy, interval = 50), "No pair of dates"); expect_error(st_transitions(s$comm, s$pred, s$xy, interval = "bad"), "interval")
  expect_output(print(tr), "st_transitions")
})

test_that("unsampled site-dates are not treated as empty communities", {
  s <- st_sim(2, n = 20, times = 6); drop <- which(s$comm$site == "s1" & s$comm$time %in% 2002:2003); comm <- s$comm[-drop, ]
  tr <- st_transitions(comm, s$pred, s$xy, interval = 1, budget = 300, seed = 1); d <- tr$p$records
  at <- function(r, col) paste(d$site[tr[[col]][r, ]]); expect_false(any(vapply(seq_len(nrow(tr$a)), function(r) "s1" %in% d$site[tr$a[r, ]] && d$time[tr$a[r, 1]] %in% 2002:2003, TRUE)))
  expect_true(all(is.finite(tr$endpoints[, "D0"])))
})

test_that("decomposition quantities satisfy their definitions at every level", {
  s <- st_sim(3, n = 25, times = 6); tr <- st_transitions(s$comm, s$pred, s$xy, interval = 1, budget = 30); d <- st_decompose(tr)
  for (lev in d) { expect_equal(lev$H, -(lev$LH + lev$GH)); expect_equal(lev$F, lev$LD + lev$GD); expect_equal(lev$N, lev$F - lev$H); expect_equal(lev$A, lev$F + lev$H); expect_equal(lev$K, lev$A - abs(lev$N)) }
  expect_equal(d$combinations$N, unname(d$combinations$D1 - d$combinations$D0), tolerance = 1e-10)
  expect_equal(nrow(d$metacommunity), 1L); expect_equal(d$metacommunity$LH, mean(d$contrasts$LH))
  expect_equal(d$contrasts$LH[1], mean(d$combinations$LH[d$combinations$period == 1]))
  z <- tr; z$phi[] <- 0; expect_true(all(is.na(st_decompose(z)$combinations$C)))                  # C is NA when the gross change is zero
})

test_that("metacommunities keep combinations within their boundaries and use their own dates", {
  s <- st_sim(6, n = 24, times = 6); mc <- setNames(rep(c("A", "B", "C"), each = 8), unique(s$comm$site)); s$comm$region <- mc[s$comm$site]
  # region C is only sampled in the last four years, so its adjacent dates differ from the others
  keep <- !(s$comm$region == "C" & s$comm$time < 2003); comm <- s$comm[keep, ]
  tr <- st_transitions(comm, s$pred, s$xy, metacommunity = "region", interval = "adjacent", budget = 60); d <- tr$p$records
  g <- function(m) d$meta[m[, 1]]; expect_true(all(g(tr$a) == tr$rows$metacommunity)); expect_true(all(d$meta[tr$a[, 2]] == tr$rows$metacommunity))       # both sites of a combination share the metacommunity
  expect_setequal(unique(tr$rows$metacommunity), c("A", "B", "C")); expect_equal(sum(tr$rows$metacommunity == "C" & tr$rows$initial < 2003), 0L)
  expect_equal(length(unique(tr$rows$period[tr$rows$metacommunity == "A"])), 5L); expect_equal(length(unique(tr$rows$period[tr$rows$metacommunity == "C"])), 3L)
  expect_equal(tr$metacommunity, tr$rows$metacommunity)
  d2 <- st_decompose(tr); expect_equal(nrow(d2$metacommunity), 3L); expect_true(!is.null(d2$overall)); expect_equal(d2$overall$LH, mean(d2$metacommunity$LH))
  expect_equal(d2$metacommunity$LH[d2$metacommunity$metacommunity == "A"], mean(d2$contrasts$LH[d2$contrasts$metacommunity == "A"]))
  w <- zetaGDUM:::.st_weights(tr$weight_group, tr$rows$metacommunity); expect_equal(sum(w), 1)
  expect_equal(as.vector(tapply(w, tr$rows$metacommunity, sum)), rep(1 / 3, 3), tolerance = 1e-12)                                    # equal weight per metacommunity
  one <- tr$rows$metacommunity == "A"; expect_equal(as.vector(tapply(w[one], tr$rows$period[one], sum)), rep(1 / 15, 5), tolerance = 1e-12)   # and per contrast within it
  ns <- setNames(rep("X", 24), unique(s$comm$site)); expect_error(st_transitions(s$comm, s$pred, s$xy, metacommunity = ns[-1]), "metacommunity")
  s2 <- s; s2$comm$region[1] <- "B"; expect_error(st_transitions(s2$comm, s$pred, s$xy, metacommunity = "region"), "more than one")
  expect_error(st_transitions(s$comm, s$pred, s$xy, metacommunity = "nope"), "metacommunity")
})
