# Rscript cost.R OUTPUT
library(multisite)
library(ggplot2)
root <- "docs/adaptive-sampling/information-budget/simultaneous"
source(file.path(root, "design.R"))
grid <- subset(campaign_grid("development"), replicate == 1L)
methods <- c(pointwise = "#32788E", bonferroni = "#B7789B", gaussian = "#438B79")
result <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  d <- grid[i, ]
  sim <- simulate_simultaneous(d, d$seed)
  do.call(rbind, lapply(names(methods), function(m) {
    t <- system.time(value <- msgdum_information(sim$community, sim$environment, order = d$order,
      exact_limit = 0, method = m, seed = d$seed + d$order * 5000L))
    stopifnot(value$summary$model_fits == 0L)
    cbind(d, method = m, seconds = unname(t[["elapsed"]]))
  }))
}))
output <- commandArgs(TRUE)[1L]
write.csv(result, file.path(output, "diagnostic-cost.csv"), row.names = FALSE)
p <- ggplot(result, aes(factor(predictors), seconds, colour = method)) +
  geom_boxplot(outlier.alpha = .3) +
  facet_wrap(vars(order), labeller = label_both) +
  scale_colour_manual(values = methods) +
  theme_classic(base_size = 11) + theme(legend.position = "bottom") +
  labs(x = "Environmental predictors", y = "Diagnostic elapsed time (seconds)", colour = NULL)
ggsave(file.path(output, "fig-diagnostic-cost.pdf"), p, width = 8, height = 5)
