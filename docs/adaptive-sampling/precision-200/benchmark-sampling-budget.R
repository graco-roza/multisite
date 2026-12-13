# Run from the repository root with multisite installed from the target branch.
library(multisite)
library(ggplot2)
library(patchwork)
set.seed(123)
output <- "docs/adaptive-sampling/precision-200"
dir.create(output, recursive = TRUE, showWarnings = FALSE)
checkpoint_dir <- Sys.getenv("MULTISITE_PRECISION_CHECKPOINT_DIR", file.path(output, ".checkpoints"))
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)

checkpoint <- function(key, expr) {
  path <- file.path(checkpoint_dir, paste0(key, ".rds"))
  if (file.exists(path)) return(readRDS(path))
  message("Running ", key)
  seconds <- system.time(value <- force(expr))[["elapsed"]]
  temp <- tempfile(tmpdir = checkpoint_dir)
  saveRDS(list(value = value, seconds = seconds), temp)
  stopifnot(file.rename(temp, path))
  list(value = value, seconds = seconds)
}
write_table <- function(x, filename) write.csv(x, file.path(output, filename), row.names = FALSE)

sim <- simulate_metacommunity(n_sites = 200, n_species = 100, breadth = 1.2,
                              abundance_mean = 2, seed = 123)
stopifnot(all(rowSums(sim$comm) > 0))
orders <- c(2L, 3L, 6L)
population <- data.frame(order = orders, possible = round(choose(nrow(sim$comm), orders)))
print(population)
total_groups <- function(k) population$possible[match(k, population$order)]
pilot <- checkpoint("pilot", msgdum_budget(
  sim$comm, sim$env, orders = orders, position = "linear",
  pilot_sets = 3000L, repeats = 20L, site_sets = 12000L, site_draws = 30L,
  relative_error = .10, absolute_error = .001, cores = 2L, seed = 123L
))
diagnostic <- pilot$value
print(diagnostic)
print(diagnostic$terms)
write_table(diagnostic$summary, "sampling-budget-recommendations.csv")
write_table(diagnostic$terms, "sampling-budget-terms.csv")
ggsave(file.path(output, "pilot-precision.pdf"), plot(diagnostic), width = 10, height = 5)
saveRDS(diagnostic, file.path(output, "diagnostic.rds"))

recommended_groups <- function(k) {
  diagnostic$summary$recommended_sets[match(k, diagnostic$summary$order)]
}
fit_effects <- function(k, m, seed) {
  total <- total_groups(k)
  if (k == 6L && m >= total) stop("Order six requires a sampled fit.")
  model <- msgdum(sim$comm, sim$env, order = k, position = "linear", ridge = .001,
                  sampling = if (m == total) "exact" else "random", n_sets = m, seed = seed)
  if (!isTRUE(model$engine$converged) || isTRUE(model$engine$constant)) {
    stop("Invalid fit at order ", k, ", budget ", m)
  }
  multisite:::.budget_effects(model, model$engine$coef, 41L)
}
term_tolerance <- function(k) {
  d <- diagnostic$terms[diagnostic$terms$order == k, ]
  setNames(d$tolerance, d$term)
}
compare_effects <- function(a, b, tolerance) {
  vapply(names(a), function(term) {
    sqrt(mean((a[[term]] - b[[term]])^2)) / tolerance[[term]]
  }, numeric(1L))
}

references <- list()
reference_history <- list()
reference_seconds <- 0
for (k in orders[orders != 6L]) {
  m <- total_groups(k)
  fitted <- checkpoint(paste0("reference-", k, "-", m), fit_effects(k, m, 20000L + k))
  references[[as.character(k)]] <- list(effects = fitted$value, budget = m, exact = TRUE)
  reference_seconds <- reference_seconds + fitted$seconds
}
m <- 250000
previous <- checkpoint(paste0("reference-6-", m), fit_effects(6L, m, 30001L))
reference_seconds <- reference_seconds + previous$seconds
iteration <- 1L
repeat {
  smaller_budget <- m
  m <- 2 * m
  current <- tryCatch(
    checkpoint(paste0("reference-6-", m), fit_effects(6L, m, 30001L + iteration)),
    error = function(e) {
      stop("Order-six reference stabilisation stopped at budget ", m,
           ". Earlier comparison checkpoints are retained. ", conditionMessage(e), call. = FALSE)
    }
  )
  reference_seconds <- reference_seconds + current$seconds
  difference <- compare_effects(current$value, previous$value, term_tolerance(6L))
  reference_history[[iteration]] <- data.frame(
    order = 6L, smaller_budget = smaller_budget, budget = m, term = names(difference),
    scaled_difference = unname(difference)
  )
  write_table(do.call(rbind, reference_history), "reference-stability.csv")
  message("Order-six reference ", format(m, big.mark = ","),
          ", maximum scaled difference ", signif(max(difference), 4))
  if (all(difference <= .5)) {
    references[["6"]] <- list(effects = current$value, budget = m, exact = FALSE)
    break
  }
  previous <- current
  iteration <- iteration + 1L
}
saveRDS(references, file.path(output, "references.rds"))

verify_budget <- function(k, m, recommended, reference) {
  truth <- reference$effects
  tolerance <- term_tolerance(k)
  exact <- m == total_groups(k)
  draws <- if (exact) {
    list(truth)
  } else {
    lapply(seq_len(20L), function(j) {
      tryCatch(fit_effects(k, m, 50000L + 100L * k + j), error = function(e) {
        message(conditionMessage(e))
        NULL
      })
    })
  }
  good <- Filter(Negate(is.null), draws)
  n <- length(good)
  do.call(rbind, lapply(names(truth), function(term) {
    numerical_sd <- rmse <- bias <- NA_real_
    if (exact) {
      numerical_sd <- rmse <- bias <- 0
    } else if (n >= 2L) {
      A <- do.call(rbind, lapply(good, "[[", term))
      numerical_sd <- sqrt(mean(apply(A, 2L, var)))
      rmse <- sqrt(mean(sweep(A, 2L, truth[[term]], "-")^2))
      bias <- sqrt(mean((colMeans(A) - truth[[term]])^2))
    }
    target <- tolerance[[term]]
    data.frame(order = k, budget = m, recommended = recommended, possible = total_groups(k),
               term = term, mc_sd = numerical_sd, rmse_reference = rmse, bias_reference = bias,
               tolerance = target, scaled_sd = numerical_sd / target,
               scaled_rmse = rmse / target, scaled_bias = bias / target, converged = n,
               failed = length(draws) - n, exact_enumeration = exact,
               reference_budget = reference$budget, reference_exact = reference$exact)
  }))
}

verification_seconds <- 0
pieces <- list()
for (k in orders) {
  recommended <- recommended_groups(k)
  budgets <- sort(unique(pmin(total_groups(k), ceiling(c(3000, recommended * c(.25, .5, 1, 2))))))
  for (m in budgets) {
    stage <- checkpoint(paste0("verification-", k, "-", m),
                        verify_budget(k, m, recommended, references[[as.character(k)]]))
    verification_seconds <- verification_seconds + stage$seconds
    stage$value$seconds <- stage$seconds
    pieces[[length(pieces) + 1L]] <- stage$value
  }
}
results <- do.call(rbind, pieces)
write_table(results, "sampling-budget-benchmark.csv")
print(subset(results, budget == recommended))

groups <- split(results, interaction(results$order, results$budget, drop = TRUE))
verification <- do.call(rbind, lapply(groups, function(d) {
  valid <- all(is.finite(d$scaled_sd)) &&
    (d$exact_enumeration[1L] || min(d$converged) >= 19L)
  data.frame(order = d$order[1L], budget = d$budget[1L], recommended = d$recommended[1L],
             max_scaled_sd = max(d$scaled_sd), max_scaled_rmse = max(d$scaled_rmse),
             max_scaled_bias = max(d$scaled_bias), converged = min(d$converged),
             failed = max(d$failed), exact_enumeration = d$exact_enumeration[1L],
             precision_pass = valid && all(d$scaled_sd <= 1),
             reference_pass = valid && all(d$scaled_rmse <= 1), seconds = d$seconds[1L])
}))
verification <- verification[order(verification$order, verification$budget), ]
print(verification)
write_table(verification, "sampling-budget-verification.csv")

results$effect <- sub(":.*", "", results$term)
recommendations <- unique(results[c("order", "recommended")])
effect_colours <- c(intercept = "#252525", position = "#B7789B",
                    spread = "#32788E", geography = "#438B79")
benchmark_theme <- theme_classic(base_size = 11) +
  theme(legend.position = "bottom", strip.background = element_blank(),
        strip.text = element_text(face = "bold"))
make_panel <- function(variable, y_label) {
  ggplot(results, aes(budget, .data[[variable]], colour = effect, group = term)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey45") +
    geom_vline(data = recommendations, aes(xintercept = recommended), linetype = "dotted") +
    geom_line(linewidth = .8) +
    geom_point(size = 2) +
    facet_wrap(~order, scales = "free_x", labeller = label_both) +
    scale_x_log10(labels = scales::label_number(big.mark = ",")) +
    scale_colour_manual(values = effect_colours) +
    labs(x = "Sampled combinations", y = y_label, colour = NULL) +
    benchmark_theme
}
p1 <- make_panel("scaled_sd", "Numerical SD / target SD")
p2 <- make_panel("scaled_rmse", "Reference RMSE / target SD")
fraction <- diagnostic$summary
fraction$sampled_percent <- 100 * fraction$recommended_sets / fraction$possible
fraction$label <- vapply(fraction$sampled_percent, function(value) {
  paste0(format(signif(value, 5), scientific = FALSE, trim = TRUE), "%")
}, character(1L))
p3 <- ggplot(fraction, aes(x = 1, y = sampled_percent)) +
  geom_point(colour = "#32788E", size = 3) +
  geom_text(aes(label = label), vjust = -.65, size = 3.5) +
  facet_wrap(~order, labeller = label_both) +
  scale_x_continuous(breaks = NULL) +
  scale_y_log10(breaks = c(.0001, .01, 1, 100),
                labels = c("0.0001", "0.01", "1", "100"),
                expand = expansion(mult = c(.1, .15))) +
  labs(x = NULL, y = "Draws / possible groups (%)") +
  benchmark_theme
figure <- (p1 / p2 / p3 +
  plot_layout(guides = "collect", heights = c(1, 1, .8)) +
  plot_annotation(tag_levels = "A", caption = paste(
    "Dashed lines indicate the precision target. Dotted lines indicate the recommended budget.",
    "References are exact for orders 2 and 3 and independently sampled for order 6."
  ))) & theme(legend.position = "bottom")
ggsave(file.path(output, "sampling-budget-benchmark.pdf"), figure, width = 11, height = 9)

coverage_stage <- checkpoint("coverage", msgdum_sampling(
  sim$env, order = orders, coverage = .80, tolerance = .25,
  min_sets = 1000L, max_sets = Inf, reference_sets = 3000L, audit_sets = 3000L,
  exact_pairwise = FALSE, position = "linear", repeats = 5L, cores = 2L, seed = 123L
))
coverage <- coverage_stage$value
print(summary(coverage))
ggsave(file.path(output, "environmental-coverage.pdf"), plot(coverage), width = 10, height = 6)

precision_audit <- checkpoint("precision-coverage-audit", {
  x <- multisite:::.coverage_scaling(sim$env)$environment
  vapply(orders, function(k) {
    m <- recommended_groups(k)
    if (m == total_groups(k)) return(1)
    groups <- sample_sets(nrow(x), k, M = m, seed = 60000L + k)
    audit <- withr::with_seed(61000L + k, multisite:::coverage_reference_cpp(nrow(x), k, 3000L))
    reference <- multisite:::.coverage_space(x, audit)
    nearest <- multisite:::.coverage_raw_audit(x, groups, reference)$nearest
    mean(nearest <= .25)
  }, numeric(1L))
})
coverage_summary <- as.data.frame(summary(coverage))
coverage_comparison <- data.frame(
  order = orders, recommended_sets = fraction$recommended_sets,
  fresh_coverage_at_precision_budget = precision_audit$value,
  coverage_budget = coverage_summary$combinations,
  fresh_audit_at_coverage_budget = coverage_summary$fresh_audit
)
print(coverage_comparison)
write_table(coverage_comparison, "environmental-coverage-comparison.csv")

runtime <- data.frame(stage = c("pilot", "reference", "verification", "coverage", "precision_coverage_audit"),
                      seconds = c(pilot$seconds, reference_seconds, verification_seconds,
                                  coverage_stage$seconds, precision_audit$seconds))
print(runtime)
write_table(runtime, "runtime.csv")
