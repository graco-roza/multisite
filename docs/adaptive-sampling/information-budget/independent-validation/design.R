validation_scenarios <- function() {
  d <- expand.grid(sites = c(80L, 140L, 180L, 300L), predictors = c(2L, 5L, 10L))
  # Six columns of a 12-run Paley design. Main-effect contrasts are balanced
  # and mutually orthogonal across the scenarios.
  residues <- (1:5)^2 %% 11L
  difference <- outer(0:10, 0:10, "-") %% 11L
  block <- matrix(ifelse(difference %in% residues, 1, -1), nrow = 11L)
  plan <- rbind(rep(1, 11L), block)
  plan <- plan[c(1, 11, 7, 8, 2, 4, 3, 9, 10, 6, 12, 5), c(1L, 2L, 4L, 5L, 7L, 10L)]
  stopifnot(all(colSums(plan) == 0), identical(unname(crossprod(plan)), diag(12, 6)))
  d$richness <- ifelse(plan[, 1L] > 0, "high", "low")
  d$occupancy <- ifelse(plan[, 2L] > 0, "high", "low")
  d$filtering <- ifelse(plan[, 3L] > 0, "strong", "weak")
  d$heterogeneity <- ifelse(plan[, 4L] > 0, "high", "low")
  d$rarity <- ifelse(plan[, 5L] > 0, "many rare", "many widespread")
  d$correlation <- ifelse(plan[, 6L] > 0, "correlated", "independent")
  d$scenario <- sprintf("S%02d", seq_len(nrow(d)))
  d
}

validation_communities <- function(cohort) {
  stopifnot(cohort %in% c("calibration", "validation"))
  d <- validation_scenarios()
  i <- rep(seq_len(nrow(d)), each = 20L)
  d <- d[i, ]
  d$replicate <- rep(seq_len(20L), nrow(d) / 20L)
  d$seed <- if (cohort == "calibration") 4300000L else 5300000L
  d$seed <- d$seed + 100L * i + d$replicate
  d$cohort <- cohort
  d$community_id <- sprintf("%s-%s-%02d", cohort, d$scenario, d$replicate)
  rownames(d) <- NULL
  d
}

simulate_validation_community <- function(d) {
  withr::with_seed(d$seed, {
    n <- d$sites
    p <- d$predictors
    taxa <- if (d$richness == "high") 125L else 44L
    rho <- if (d$correlation == "correlated") .80 else 0
    covariance <- rho^abs(outer(seq_len(p), seq_len(p), "-"))
    env <- as.data.frame(scale(matrix(rnorm(n * p), ncol = p) %*% chol(covariance)))
    names(env) <- paste0("E", seq_len(p))
    relevant <- seq_len(max(1L, ceiling(.6 * p)))
    optima <- matrix(rnorm(length(relevant) * taxa, sd = .9), nrow = length(relevant))
    mismatch <- matrix(0, n, taxa)
    for (j in relevant) mismatch <- mismatch + outer(env[[j]], optima[j, ], "-")^2 / length(relevant)
    filtering <- if (d$filtering == "strong") 2.4 else .8
    breadth <- runif(taxa, .65, 1.4)
    baseline <- if (d$occupancy == "high") runif(taxa, .48, .92) else runif(taxa, .17, .58)
    rare <- seq_len(taxa) > round(taxa * if (d$rarity == "many rare") .25 else .78)
    baseline[rare] <- baseline[rare] * runif(sum(rare), .05, .25)
    breadth[1:4] <- 1.8
    baseline[1:4] <- pmax(baseline[1:4], if (d$occupancy == "high") .70 else .48)
    niche <- exp(-filtering * sweep(mismatch, 2L, 2 * breadth^2, "/"))
    probability <- sweep(niche, 2L, baseline, "*")
    presence <- matrix(runif(n * taxa), n) < probability
    sigma <- if (d$heterogeneity == "high") 1.10 else .25
    multiplier <- exp(rnorm(n * taxa, sd = sigma) - sigma^2 / 2)
    abundance <- matrix(rpois(n * taxa, 4 * niche * multiplier), n) + 1
    community <- presence * abundance
    for (i in which(rowSums(community) == 0)) {
      j <- which.max(probability[i, ])
      community[i, j] <- abundance[i, j]
    }
    community <- community[, colSums(community) > 0L, drop = FALSE]
    colnames(community) <- paste0("Taxon_", seq_len(ncol(community)))
    list(community = community, environment = env, type = "abundance",
         relevant = names(env)[relevant])
  })
}

ecological_summary <- function(x) {
  occ <- colMeans(x > 0)
  counts <- x[x > 0]
  data.frame(realised_richness = ncol(x), local_richness = mean(rowSums(x > 0)),
             mean_occupancy = mean(occ), rare_fraction = mean(occ < .10),
             widespread_fraction = mean(occ >= .40), abundance_cv = sd(counts) / mean(counts))
}
