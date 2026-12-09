# Optional external comparison. Run with both multisite and gdmmTMB installed.
library(multisite)
library(testthat)

test_that("at order 2 the model reproduces the published pairwise GDUM", {
  sim <- simulate_metacommunity(40, 50, seed = 8)
  P <- (sim$comm > 0) * 1
  idx <- sample_sets(40, 2)
  d <- msgdum_design(sim$env, idx)
  r <- msgdum_response(sim$comm, idx, "turnover")
  mine <- msgdum_fit(d, r$y, r$trials)
  a <- rowSums(P[idx[, 1], ] * P[idx[, 2], ])
  rich <- rowSums(P)
  mn <- pmin(rich[idx[, 1]] - a, rich[idx[, 2]] - a)
  den <- a + mn
  keep <- den > 0
  theirs <- suppressWarnings(suppressMessages(gdmmTMB::gdmm(Y_diss = mn[keep], Y_den = den[keep], D = as.data.frame(idx[keep, ]), X = sim$env,
    diss_formula = ~ gdmmTMB::isp(env1) + gdmmTMB::isp(env2), uniq_formula = ~ scale(env1) + scale(env2), mono = TRUE, family = "binomial", bboot = FALSE)))
  rp <- theirs$obj$report(theirs$obj$env$last.par.best)
  expect_gt(cor(unname(mine$lambda), rp$lambda), 0.9)
})
