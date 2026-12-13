# Run from the repository root with this version of multisite installed.
library(multisite)
library(ggplot2)

sim <- simulate_metacommunity(n_sites = 200, n_species = 100, breadth = 1.2,
                              abundance_mean = 2, seed = 123)
community_regular <- sim$comm
set.seed(124)
community_sparse <- community_regular
retain <- matrix(stats::runif(length(community_sparse)) < .20, nrow = nrow(community_sparse))
community_sparse[!retain] <- 0
for (i in which(rowSums(community_sparse) == 0)) {
  occupied <- which(community_regular[i, ] > 0)
  j <- occupied[sample.int(length(occupied), 1L)]
  community_sparse[i, j] <- community_regular[i, j]
}
environment <- sim$env
strata <- cut(environment[[1L]], breaks = unique(stats::quantile(environment[[1L]], seq(0, 1, .25))),
              include.lowest = TRUE)
communities <- list(regular = community_regular, sparse = community_sparse)
output <- "docs/adaptive-sampling/joint-representation"
dir.create(output, recursive = TRUE, showWarnings = FALSE)
write_table <- function(x, scenario, suffix) {
  write.csv(x, file.path(output, paste0(scenario, "-", suffix, ".csv")), row.names = FALSE)
}

common_checkpoints <- function(result) {
  h <- result$history
  if (!nrow(h)) return(data.frame())
  groups <- split(h, interaction(h$order, h$strategy, h$budget, drop = TRUE))
  groups <- Filter(function(d) nrow(d) == result$settings$repeats, groups)
  metrics <- c("environmental_coverage", "response_coverage", "joint_coverage",
               "marginal_distance", "projected_distance", "shared_fraction",
               "weighted_shared_fraction", "effective_sample_size", "ess_fraction")
  do.call(rbind, lapply(groups, function(d) {
    cbind(d[1L, c("order", "strategy", "budget")],
          as.list(colMeans(d[metrics])), repetitions = nrow(d))
  }))
}

for (scenario in names(communities)) {
  runtime <- system.time({
    result <- msgdum_sampling(
      community = communities[[scenario]], environment = environment, order = c(2L, 3L, 6L),
      strategy = c("uniform", "species", "environmental"), strata = strata, coverage = .80,
      response_coverage = .80, joint_coverage = .80, distribution_tolerance = .10,
      tolerance = .25, min_sets = 1000L, max_sets = Inf, reference_sets = 3000L,
      audit_sets = 3000L, exact_pairwise = FALSE, repeats = 30L, cores = 2L, seed = 123
    )
  })
  print(summary(result))
  print(result$reference_diagnostics)
  write_table(summary(result), scenario, "summary")
  write_table(result$history, scenario, "history")
  write_table(result$repetitions, scenario, "repetitions")
  write_table(result$audit, scenario, "audit")
  write_table(result$reference_diagnostics, scenario, "reference")
  write_table(common_checkpoints(result), scenario, "common-checkpoints")
  write_table(data.frame(scenario = scenario, seconds = runtime[["elapsed"]]), scenario, "runtime")
  ggsave(file.path(output, paste0(scenario, "-coverage.pdf")), plot(result), width = 12, height = 10)
  ggsave(file.path(output, paste0(scenario, "-budget.pdf")), plot(result, type = "budget"),
         width = 11, height = 4)
}
