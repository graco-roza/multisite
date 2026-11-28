# Niche-filtered communities with temporally persistent latent thresholds.
# S1 varies among sites only, T1 through time only (plus minor site noise), N1 and N2 are inert.
st6_simulate <- function(seed, scenario = c("spatial", "temporal", "joint", "null"), n = 40L, times = 15L,
                         species = 120L, effect = 1, persistence = .9, irregular = FALSE) {
  scenario <- match.arg(scenario)
  set.seed(seed)
  xy <- matrix(runif(2 * n), n, 2, dimnames = list(as.character(seq_len(n)), NULL))
  time <- cumsum(c(0, if (irregular) sample(c(.35, 1, 2.4), times - 1, TRUE) else rep(1, times - 1)))
  ar <- function() { z <- as.numeric(stats::filter(rnorm(times + 10), .5, "recursive")); z[-(1:10)] }
  S1 <- rnorm(n) + 1.2 * scale(xy[, 1])[, 1]
  T1 <- ar()
  E <- array(0, c(n, times, 4), dimnames = list(NULL, NULL, c("S1", "T1", "N1", "N2")))
  E[, , 1] <- S1
  E[, , 2] <- outer(rnorm(n, 0, .1), T1, "+")
  E[, , 3] <- outer(rnorm(n), ar(), "+") + rnorm(n * times, 0, .35)
  E[, , 4] <- outer(rnorm(n), rnorm(times, 0, .6), "+")
  for (j in 1:4) E[, , j] <- as.vector(scale(as.vector(E[, , j])))
  alpha <- rnorm(species, -.8, 1)
  bS <- rnorm(species) * effect * (scenario %in% c("spatial", "joint"))
  bT <- rnorm(species) * effect * (scenario %in% c("temporal", "joint"))
  z <- matrix(rnorm(n * species), n)
  X <- array(FALSE, c(n, times, species))
  for (t in seq_len(times)) {
    if (t > 1) {
      rho <- persistence^(time[t] - time[t - 1])
      z <- rho * z + sqrt(1 - rho^2) * matrix(rnorm(n * species), n)
    }
    X[, t, ] <- z < qnorm(plogis(outer(E[, t, 1], bS) + outer(E[, t, 2], bT) + rep(alpha, each = n)))
  }
  list(records = data.frame(site = as.character(rep(seq_len(n), times)), time = rep(time, each = n)),
       incidence = matrix(X, n * times, species), env = matrix(E, n * times, 4, dimnames = list(NULL, dimnames(E)[[3]])),
       xy = xy, times = time,
       blocks = setNames(as.integer(cut(rank(xy[, 1]), 4, labels = FALSE)), rownames(xy)))
}

# Independent two-survey episodes. Partner sites either keep or exchange their environment, so each
# partner pair has exactly unchanged position and spread. Regional balanced redistribution is
# concentrated in sites with large local environmental change (strength > 0) or is environment free.
st6_reorganisation <- function(seed, n = 60L, episodes = 12L, species = 150L, strength = 1) {
  set.seed(seed)
  if (n %% 2L) stop("Use an even number of sites.")
  partner <- matrix(seq_len(n), n / 2, 2, byrow = TRUE)
  times <- rep(seq_len(episodes) * 10, each = 2) + c(0, 1)
  X <- array(FALSE, c(n, 2 * episodes, species))
  E <- array(0, c(n, 2 * episodes, 2), dimnames = list(NULL, NULL, c("E1", "noise")))
  p_site <- plogis(rnorm(species, -.6, .8))
  for (h in seq_len(episodes)) {
    e <- rnorm(n); swap <- runif(n / 2) < .5
    f <- e
    f[partner[swap, 1]] <- e[partner[swap, 2]]; f[partner[swap, 2]] <- e[partner[swap, 1]]
    E[, 2 * h - 1, 1] <- e; E[, 2 * h, 1] <- f
    E[, 2 * h - 1, 2] <- rnorm(n); E[, 2 * h, 2] <- rnorm(n)
    # Partners initially share most occurrences, so local reshuffling tends to differentiate them.
    base <- matrix(runif(n / 2 * species) < rep(p_site, each = n / 2), n / 2)
    x <- base[rep(seq_len(n / 2), each = 2), ]
    flip <- matrix(runif(n * species) < .1, n)
    x <- xor(x, flip & matrix(runif(n * species) < rep(p_site, each = n), n))
    y <- x
    exposure <- exp(strength * 1.5 * pmin(abs(f - e), 2.5))
    for (s in seq_len(species)) {
      on <- which(x[, s]); off <- which(!x[, s])
      r <- min(rbinom(1, length(on), .12), length(off))
      if (!r) next
      y[on[sample.int(length(on), r, prob = exposure[on])], s] <- FALSE
      y[off[sample.int(length(off), r, prob = exposure[off])], s] <- TRUE
    }
    X[, 2 * h - 1, ] <- x; X[, 2 * h, ] <- y
  }
  list(records = data.frame(site = as.character(rep(seq_len(n), 2 * episodes)), time = rep(times, each = n)),
       incidence = matrix(X, n * 2 * episodes, species),
       env = matrix(E, n * 2 * episodes, 2, dimnames = list(NULL, dimnames(E)[[3]])),
       partner = partner, windows = lapply(seq_len(episodes), function(h) as.list(times[2 * h - 1:0])),
       blocks = setNames(rep(1:3, length.out = n / 2)[rep(seq_len(n / 2), each = 2)], as.character(seq_len(n))))
}
