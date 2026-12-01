# Small niche-filtered metacommunity for the spatiotemporal tests. S1 varies among sites only, T1 through time only, N1 is inert.
# scenario: "spatial" (species respond to S1), "temporal" (T1), "null" (neither).
st_sim <- function(seed = 1, n = 40L, times = 10L, species = 80L, scenario = c("spatial", "temporal", "null"), effect = 2) {
  scenario <- match.arg(scenario); set.seed(seed)
  sites <- paste0("s", seq_len(n))
  xy <- data.frame(lon = runif(n, 5, 25), lat = runif(n, 50, 62), row.names = sites)
  S1 <- rnorm(n); T1 <- as.numeric(stats::filter(rnorm(times + 5), .5, "recursive"))[-(1:5)]
  N1 <- matrix(rnorm(n * times), n)
  eta0 <- rnorm(species, -.5, .8)
  bS <- rnorm(species) * effect * (scenario == "spatial"); bT <- rnorm(species) * effect * (scenario == "temporal")
  X <- array(0L, c(n, times, species)); z <- matrix(rnorm(n * species), n)
  for (t in seq_len(times)) {
    z <- .9 * z + sqrt(1 - .81) * matrix(rnorm(n * species), n)
    X[, t, ] <- z < qnorm(plogis(outer(S1, bS) + T1[t] * rep(bT, each = n) + rep(eta0, each = n)))
  }
  key <- data.frame(site = rep(sites, times), time = rep(seq_len(times) + 2000L, each = n), stringsAsFactors = FALSE)
  comm <- cbind(key, matrix(X, n * times, species, dimnames = list(NULL, paste0("sp", seq_len(species)))))
  pred <- cbind(key, S1 = rep(S1, times), T1 = rep(T1, each = n), N1 = as.vector(N1))
  list(comm = comm, pred = pred, xy = xy)
}
