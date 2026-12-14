# A balanced 12-cell fraction. All pairs of binary regimes occur equally often.
scenario_design <- function() {
  d <- expand.grid(sites = c(80L, 140L, 180L, 300L), predictors = c(2L, 5L, 10L))
  block <- match(d$sites, unique(d$sites)) - 1L
  shift <- match(d$predictors, unique(d$predictors)) - 1L
  run <- (block + shift) %% 4L
  d$correlation <- ifelse(run %in% c(0L, 1L), "weak", "strong")
  d$density <- ifelse(run %in% c(0L, 2L), "dense", "sparse")
  d$filtering <- ifelse(run %in% c(0L, 3L), "weak", "strong")
  d$scenario <- sprintf("S%02d", seq_len(nrow(d)))
  d
}

simulate_simultaneous <- function(scenario, seed) {
  withr::with_seed(seed, {
    n <- scenario$sites
    p <- scenario$predictors
    taxa <- 60L
    rho <- if (scenario$correlation == "strong") .85 else .15
    covariance <- rho^abs(outer(seq_len(p), seq_len(p), "-"))
    env <- as.data.frame(scale(matrix(rnorm(n * p), ncol = p) %*% chol(covariance)))
    names(env) <- paste0("E", seq_len(p))
    relevant <- if (p == 2L) 1:2 else seq_len(ceiling(.6 * p))
    optima <- matrix(rnorm(length(relevant) * taxa, sd = .9), nrow = length(relevant))
    mismatch <- matrix(0, n, taxa)
    for (j in relevant) {
      mismatch <- mismatch + outer(env[[j]], optima[j, ], "-")^2 / length(relevant)
    }
    filtering <- if (scenario$filtering == "strong") 2.4 else .8
    breadth <- runif(taxa, .65, 1.4)
    baseline <- if (scenario$density == "sparse") runif(taxa, .08, .42) else runif(taxa, .45, .90)
    breadth[1:6] <- if (scenario$filtering == "strong") 1.8 else 2.4
    baseline[1:6] <- if (scenario$density == "sparse") .68 else .9
    niche <- exp(-filtering * sweep(mismatch, 2L, 2 * breadth^2, "/"))
    presence <- matrix(runif(n * taxa), n) < sweep(niche, 2L, baseline, "*")
    abundance <- matrix(rpois(n * taxa, 4 * niche), n) + 1
    community <- presence * abundance
    for (i in which(rowSums(community) == 0)) {
      j <- which.max(niche[i, ] * baseline)
      community[i, j] <- abundance[i, j]
    }
    colnames(community) <- paste0("Taxon_", seq_len(taxa))
    list(community = community, environment = env, relevant = names(env)[relevant],
         strength = filtering)
  })
}

campaign_grid <- function(cohort) {
  d <- scenario_design()
  grid <- expand.grid(scenario = d$scenario, replicate = seq_len(20L),
                      order = c(2L, 3L, 5L, 8L), stringsAsFactors = FALSE)
  seed_base <- if (cohort == "development") 1150000L else 2150000L
  grid$seed <- seed_base + 100L * match(grid$scenario, d$scenario) + grid$replicate
  grid$id <- sprintf("%s-%s-%02d-k%d", cohort, grid$scenario, grid$replicate, grid$order)
  cbind(grid, d[match(grid$scenario, d$scenario), setdiff(names(d), "scenario")])
}
