# Every species can be gained (driver E1) and lost (driver E2). Two noise predictors are inert.
# A site has a fixed species suitability along E1's spatial axis only through the history of gains.
st7_rates <- function(E0, E1, effect, base) list(
  gain = plogis(outer(effect * (.6 * E0[, 1] + .8 * (E1[, 1] - E0[, 1])), rep(1, length(base$g))) + rep(base$g, each = nrow(E0))),
  loss = plogis(outer(effect * (.6 * E0[, 2] + .8 * (E1[, 2] - E0[, 2])), rep(1, length(base$l))) + rep(base$l, each = nrow(E0))))
st7_step <- function(x, r) { u <- matrix(runif(length(x)), nrow(x)); ifelse(x, u >= r$loss, u < r$gain) }
st7_simulate <- function(seed, effect = 1, n = 60L, S = 150L, times = 20L) {
  set.seed(seed); xy <- matrix(runif(2 * n), n)
  ar <- function() as.numeric(stats::filter(rnorm(times, 0, .45), .7, method = "recursive"))
  E <- array(0, c(n, times, 4), dimnames = list(NULL, NULL, c("E1", "E2", "noise1", "noise2")))
  for (j in 1:4) E[, , j] <- scale(as.vector(outer(rnorm(n, 0, .5), ar(), "+") + matrix(rnorm(n * times, 0, .35), n)))
  E[is.na(E)] <- 0
  base <- list(g = rnorm(S, -2.8, .7), l = rnorm(S, -2.3, .7)); X <- array(FALSE, c(n, times, S))
  x <- matrix(runif(n * S) < rep(plogis(base$g - base$l), each = n), n)
  for (b in 1:8) x <- st7_step(x, st7_rates(E[, 1, ], E[, 1, ], effect, base))
  X[, 1, ] <- x
  for (t in 2:times) { x <- st7_step(x, st7_rates(E[, t - 1, ], E[, t, ], effect, base)); X[, t, ] <- x }
  list(records = data.frame(site = as.character(rep(seq_len(n), times)), time = rep(seq_len(times), each = n)),
       incidence = matrix(X, n * times, S), env = matrix(E, n * times, 4, dimnames = list(NULL, dimnames(E)[[3]])), n = n, effect = effect, base = base)
}
# Conditional mean components given the observed state before each transition.
st7_truth <- function(sim, p, z, draws = 40L) {
  row <- match(paste(sim$records$site, sim$records$time), paste(p$records$site, p$records$time)); stopifnot(identical(row, seq_along(row)))
  a <- do.call(rbind, z$rows$a); b <- do.call(rbind, z$rows$b); tot <- 0
  g <- sim$incidence; i0 <- seq_len(nrow(g) - sim$n); i1 <- i0 + sim$n
  r <- st7_rates(sim$env[i0, ], sim$env[i1, ], sim$effect, sim$base)
  for (h in seq_len(draws)) { y <- g; y[i1, ] <- st7_step(g[i0, ], r)
    k <- if (z$type == "local") st7_local(g[a[, 1], ], y[b[, 1], ]) else { o <- st7_pair(g[a[, 1], ], g[a[, 2], ], y[b[, 1], ], y[b[, 2], ]); cbind(o$four, o$cross) }
    tot <- tot + k }
  tot / draws
}
