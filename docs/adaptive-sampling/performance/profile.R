library(multisite)
args <- commandArgs(TRUE)
mode <- args[1]
set.seed(123)
n <- 100L
env <- setNames(as.data.frame(matrix(rnorm(n * 3), n) %*% matrix(rnorm(24), 3) +
                 matrix(rnorm(n * 8, sd = .4), n)), paste0("X", 1:8))
coordinates <- cbind(runif(n, -100, -90), runif(n, 40, 50))
run <- function() switch(mode,
  load = NULL,
  sets = {
    sampler <- multisite:::coverage_sampler_cpp(1055, 3, lchoose(1055, 3))
    for (i in seq_len(20)) indices <- multisite:::coverage_draw_cpp(sampler, 100000L)
    dim(indices)
  },
  raw = {
    x <- matrix(rnorm(150000L * 17), ncol=17)
    ref <- matrix(rnorm(500L * 17), ncol=17)
    multisite:::.coverage_nearest(x, ref)[1]
  },
  design = {
    idx <- multisite:::coverage_reference_cpp(n, 6, 500000L)
    dist <- coords_dist(coordinates, TRUE)
    multisite:::.coverage_regression(env, idx, NULL, dist, .25, "nonlinear")
  },
  fit = ,
  "fit-large" = {
    c <- simulate_metacommunity(n, 40, seed=111)$comm
    model <- msgdum(c, env, order=6, n_sets=if (mode == "fit") 500000L else 1500000L, coordinates=coordinates,
                    geographic=TRUE, lonlat=TRUE, position="linear", seed=123)
    summary(model)$metrics
  },
  ecological = {
    d <- msgdum_sampling(env, order=c(2,3,6), coordinates=coordinates, geographic=TRUE,
      lonlat=TRUE, coverage=.8, tolerance=.25, min_sets=500L, max_sets=Inf, reference_sets=500L,
      audit_sets=500L, repeats=3L, exact_pairwise=FALSE, cores=1L, seed=123)
    print(summary(d))
    if (length(args) > 1L) saveRDS(d, args[2L])
  })
print(system.time(print(run())))
