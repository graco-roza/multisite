script_started <- proc.time()[["elapsed"]]
library(multisite)
library(ggplot2)
set.seed(123)
output <- "docs/adaptive-sampling/precision"
dir.create(output, recursive = TRUE, showWarnings = FALSE)

sim <- simulate_metacommunity(
  n_sites = 24, n_species = 35, breadth = 1.2, abundance_mean = 2, seed = 123
)
stopifnot(all(rowSums(sim$comm) > 0))
orders <- c(2L, 3L)
elapsed <- system.time({
  diagnostic <- msgdum_budget(
    sim$comm, sim$env, orders = orders, position = "linear",
    pilot_sets = 128L, repeats = 12L, site_sets = 512L, site_draws = 20L,
    relative_error = .10, absolute_error = .001, cores = 1L, seed = 123L
  )
})
print(diagnostic)
print(diagnostic$terms)
print(elapsed)
write.csv(diagnostic$summary, file.path(output, "sampling-budget-recommendations.csv"),
          row.names = FALSE)
write.csv(diagnostic$terms, file.path(output, "sampling-budget-terms.csv"),
          row.names = FALSE)
ggsave(file.path(output, "pilot-precision.pdf"), plot(diagnostic), width = 8, height = 4.5)

effects <- function(model) multisite:::.budget_effects(model, model$engine$coef, 41L)
verification_time <- system.time({
  results <- lapply(orders, function(k) {
    total <- choose(nrow(sim$comm), k)
    recommended <- diagnostic$summary$recommended_sets[diagnostic$summary$order == k]
    budgets <- sort(unique(pmin(total, c(128, 256, 512, 1024, recommended,
                                         2 * recommended, total))))
    fit <- function(m, seed) {
      msgdum(sim$comm, sim$env, order = k, position = "linear",
              sampling = if (m == total) "exact" else "random", n_sets = m, seed = seed)
    }
    exact <- fit(total, 1L)
    stopifnot(isTRUE(exact$engine$converged))
    truth <- effects(exact)
    tolerance <- diagnostic$terms[diagnostic$terms$order == k, ]
    do.call(rbind, lapply(budgets, function(m) {
      draws <- if (m == total) {
        rep(list(truth), 20L)
      } else {
        lapply(seq_len(20L), function(j) {
          model <- fit(m, 10000L + j)
          if (isTRUE(model$engine$converged)) effects(model)
        })
      }
      good <- !vapply(draws, is.null, logical(1))
      n_converged <- sum(good)
      if (n_converged < 19L) {
        stop("Insufficient convergence at order ", k, ", budget ", m)
      }
      draws <- draws[good]
      do.call(rbind, lapply(names(truth), function(term) {
        A <- do.call(rbind, lapply(draws, "[[", term))
        numerical_sd <- sqrt(mean(apply(A, 2L, var)))
        error <- sqrt(mean(sweep(A, 2L, truth[[term]], "-")^2))
        bias <- sqrt(mean((colMeans(A) - truth[[term]])^2))
        target <- tolerance$tolerance[match(term, tolerance$term)]
        data.frame(order = k, budget = m, term = term, mc_sd = numerical_sd,
                   rmse_exact = error, bias_exact = bias, tolerance = target,
                   scaled_sd = numerical_sd / target, scaled_rmse = error / target,
                   recommended = recommended, converged = n_converged)
      }))
    }))
  })
})
results <- do.call(rbind, results)
print(results)
verification <- aggregate(cbind(scaled_sd, scaled_rmse) ~ order + budget, results, max)
print(verification)
recommended_results <- subset(results, budget == recommended)
print(recommended_results)
write.csv(results, file.path(output, "sampling-budget-benchmark.csv"), row.names = FALSE)
write.csv(verification, file.path(output, "sampling-budget-verification.csv"), row.names = FALSE)

library(patchwork)
results$effect <- sub(":.*", "", results$term)
recommendations <- unique(results[c("order", "recommended")])
benchmark_theme <- theme_classic(base_size = 11) +
  theme(legend.position = "bottom", strip.background = element_blank(),
        strip.text = element_text(face = "bold"))
effect_colours <- c(intercept = "#252525", position = "#B7789B",
                    spread = "#32788E", geography = "#438B79")
make_panel <- function(variable, y_label) {
  ggplot(results, aes(x = budget, y = .data[[variable]], colour = effect, group = term)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey45") +
    geom_vline(data = recommendations, aes(xintercept = recommended),
               linetype = "dotted", linewidth = .7) +
    geom_line(linewidth = .8) +
    geom_point(size = 2) +
    facet_wrap(~order, scales = "free_x", labeller = label_both) +
    scale_x_log10(labels = scales::label_number(big.mark = ",")) +
    scale_colour_manual(values = effect_colours) +
    labs(x = "Sampled combinations", y = y_label, colour = NULL) +
    benchmark_theme
}
p1 <- make_panel("scaled_sd", "Numerical SD / target SD")
p2 <- make_panel("scaled_rmse", "RMSE from exact fit / target SD")
figure <- (p1 / p2 + plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A", caption = paste(
    "Horizontal dashed lines indicate the numerical precision target.",
    "Vertical dotted lines indicate the recommended sampling budget."
  ))) & theme(legend.position = "bottom")
ggsave(file.path(output, "sampling-budget-benchmark.pdf"), figure, width = 8, height = 7)

coverage_time <- system.time({
  coverage <- msgdum_sampling(
    sim$env, order = c(2L, 3L), coverage = .80, tolerance = .25,
    min_sets = 32L, max_sets = Inf, reference_sets = 200L, audit_sets = 200L,
    exact_pairwise = FALSE, repeats = 3L, cores = 1L, seed = 123L
  )
})
print(summary(coverage))
ggsave(file.path(output, "environmental-coverage.pdf"), plot(coverage), width = 9, height = 6)
history <- coverage$uncertainty$history
stops <- coverage$uncertainty$selection
at_stop <- merge(stops, history[c("order", "replicate", "n_sets", "reference_coverage",
                                 "coverage", "site_coverage", "improvement")],
                 by.x = c("order", "replicate", "selected_budget"),
                 by.y = c("order", "replicate", "n_sets"), sort = TRUE)
names(at_stop)[names(at_stop) == "coverage"] <- "pilot_audit_coverage"
eligible <- history[history$reference_coverage >= coverage$target &
                    history$site_coverage >= coverage$site_target, ]
first <- aggregate(n_sets ~ order + replicate, eligible, min)
stopifnot(nrow(at_stop) == nrow(stops), nrow(first) == nrow(stops),
          identical(at_stop$selected_budget[order(at_stop$order, at_stop$replicate)],
                    first$n_sets[order(first$order, first$replicate)]))
print(at_stop)
write.csv(at_stop, file.path(output, "environmental-coverage-stopping.csv"), row.names = FALSE)
write.csv(as.data.frame(summary(coverage)), file.path(output, "environmental-coverage-audit.csv"),
          row.names = FALSE)
write.csv(data.frame(stage = c("pilot", "verification", "coverage", "total"),
                     seconds = c(elapsed[["elapsed"]], verification_time[["elapsed"]],
                                 coverage_time[["elapsed"]], proc.time()[["elapsed"]] - script_started)),
          file.path(output, "runtime.csv"), row.names = FALSE)
