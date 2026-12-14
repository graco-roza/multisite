simulate_information_community <- function(scenario, seed, n_sites = 80L) {
  stopifnot(scenario %in% LETTERS[1:4])
  withr::with_seed(seed, {
    n <- n_sites
    taxa <- 60L
    sparse <- scenario %in% c("B", "D")
    dimensional <- scenario %in% c("C", "D")
    gradients <- matrix(rnorm(n * 4L), ncol = 4L)
    environment <- cbind(E1 = gradients[, 1L], E2 = gradients[, 2L])
    if (dimensional) environment <- cbind(
      environment, E3 = .75 * gradients[, 1L] + .66 * gradients[, 3L],
      E4 = gradients[, 4L], E5 = .70 * gradients[, 2L] + rnorm(n, sd = .72)
    )
    environment <- as.data.frame(scale(environment))
    active <- if (dimensional) 1:4 else 1:2 # E5 has no direct ecological effect.
    optima <- matrix(rnorm(taxa * length(active), sd = .8), ncol = taxa)
    strength <- runif(1, .70, 1.45)
    suitability <- matrix(0, n, taxa)
    for (j in seq_along(active)) {
      # Correlated predictors retain separate ecological effects in C and D.
      suitability <- suitability + (outer(environment[[active[j]]], optima[j, ], "-") *
                                       if (j > 2L) .75 else 1)^2
    }
    breadth <- if (sparse) runif(taxa, .65, 1.05) else runif(taxa, 1.10, 1.80)
    baseline <- if (sparse) runif(taxa, .10, .45) else runif(taxa, .35, .9)
    # A few generalists preserve some sharing, even in sparse scenarios.
    breadth[1:6] <- if (sparse) 1.9 else 2.4
    baseline[1:6] <- if (sparse) .72 else .93
    niche <- exp(-strength * sweep(suitability, 2L, 2 * breadth^2, "/"))
    presence <- matrix(runif(n * taxa), n) < sweep(niche, 2L, baseline, "*")
    abundance <- matrix(rpois(n * taxa, lambda = 3 * niche), n) + 1
    community <- presence * abundance
    for (i in which(rowSums(community) == 0)) {
      j <- which.max(niche[i, ] * baseline)
      community[i, j] <- abundance[i, j]
    }
    colnames(community) <- paste0("Taxon_", seq_len(taxa))
    list(community = community, environment = environment, strength = strength)
  })
}
