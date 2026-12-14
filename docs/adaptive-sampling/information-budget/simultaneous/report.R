# Rscript report.R CHECKPOINTS COHORT OUTPUT
library(ggplot2)
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
store <- args[1L]
cohort <- args[2L]
output <- args[3L]
dir.create(output, recursive = TRUE, showWarnings = FALSE)
archive <- function(x, name) write.csv(x, file.path(output, paste0(name, ".csv")), row.names = FALSE)
bind <- function(xs) do.call(rbind, xs)
annotate <- function(case, result) {
  head <- case[rep(1L, nrow(result)), , drop = FALSE]
  rownames(head) <- NULL
  cbind(head, result)
}
plans <- readRDS(file.path(store, paste0("plans-", cohort, ".rds")))
paths <- file.path(store, paste0(vapply(plans, function(p) p$scenario$id, character(1)), ".rds"))
results <- lapply(paths[file.exists(paths)], readRDS)
archive(bind(lapply(plans, function(p) annotate(p$scenario, p$summaries[setdiff(names(p$summaries), "order")]))),
        "pilot-forecasts")
archive(bind(lapply(plans, function(p) annotate(p$scenario, p$critical))), "pilot-criticals")
archive(bind(lapply(results, function(r) annotate(r$case, cbind(reference = r$reference$status,
       reference_budget = r$reference$size, reference_error = r$reference$agreement,
       budget_factor = if (is.null(r$budgets$budget_factor)) 1 else r$budgets$budget_factor,
       r$budgets[setdiff(names(r$budgets), "budget_factor")])))),
        "budget-status")
archive(bind(lapply(results, function(r) {
  h <- r$reference$history
  if (nrow(h)) annotate(r$case, h)
})), "reference-history")

rows <- lapply(results, function(r) {
  f <- r$fits
  if (is.null(f)) return(NULL)
  r$budgets$exact <- r$budgets$sampling == "exact"
  r$budgets$status <- NULL
  if (is.null(r$budgets$budget_factor)) r$budgets$budget_factor <- 1
  f <- merge(r$budgets, f, by = c("budget", "exact"))
  if (!nrow(f)) return(NULL)
  f <- annotate(r$case, f)
  successful <- split(f$budget[f$passed], f$repetition[f$passed])
  minima <- vapply(successful, min, numeric(1L))
  f$first_passing_tested_budget <- unname(minima[as.character(f$repetition)])
  f
})
fits <- bind(rows)
if (is.null(fits)) quit(save = "no")
archive(fits, "fit-results")
random <- subset(fits, !exact)
exact <- subset(fits, exact)
archive(exact, "exact-fits")
profile <- lapply(results, function(r) {
  path <- file.path(store, paste0(r$case$id, "-rss.csv"))
  if (!file.exists(path)) return(NULL)
  x <- read.csv(path)
  if (nrow(x)) annotate(r$case, x)
})
archive(bind(profile), "observed-peak-rss")
if (!nrow(random) || cohort == "empirical") quit(save = "no")

# Estimate uncertainty by resampling communities within each scenario.
# Keep orders and sampling repetitions together within their ecological cluster.
cluster_interval <- function(d, probabilities = c(.025, .975)) {
  values <- tapply(d$passed, interaction(d$scenario, d$replicate, drop = TRUE), mean)
  strata <- split(as.numeric(values), sub("\\..*$", "", names(values)))
  withr::with_seed(123L, {
    means <- replicate(2000L, mean(unlist(lapply(strata, function(v) v[sample.int(
      length(v), replace = TRUE
    )]))))
    unname(quantile(means, probabilities))
  })
}
summarise <- function(data, columns) {
  groups <- split(data, do.call(interaction, c(data[columns], list(drop = TRUE))))
  bind(lapply(groups, function(d) {
    d <- d[order(d$id, d$repetition), ]
    ranks <- interaction(d$scenario, d$replicate, drop = TRUE)
    estimand <- function(col) mean(tapply(d[[col]], ranks, mean))
    interval <- cluster_interval(d)
    data.frame(d[1L, columns, drop = FALSE], communities = nlevels(ranks),
               random_fits = nrow(d), pass = estimand("passed"), lower = interval[1L],
               upper = interval[2L], position = estimand("position_pass"),
               spread = estimand("spread_pass"), median_budget = median(d$budget),
               nonconverged = sum(d$status != "converged"))
  }))
}
reliability <- summarise(random, c("method", "safety", "budget_factor"))
by_order <- summarise(random, c("method", "safety", "budget_factor", "order", "scenario"))
archive(reliability, "random-reliability")
archive(by_order, "random-reliability-by-scenario")
methods_present <- sort(unique(random$method))
pairs <- if (length(methods_present) >= 2L) combn(methods_present, 2L, simplify = FALSE) else list()
paired <- lapply(pairs, function(m) {
  key <- c("id", "scenario", "replicate", "repetition", "order", "safety", "budget_factor")
  a <- random[random$method == m[1L], c(key, "passed", "budget")]
  b <- random[random$method == m[2L], c(key, "passed", "budget")]
  p <- merge(a, b, by = key)
  if (!nrow(p)) return(NULL)
  p$method_a <- m[1L]
  p$method_b <- m[2L]
  p
})
archive(bind(paired), "matched-random-fits")
methods <- c(pointwise = "#32788E", bonferroni = "#B7789B", gaussian = "#438B79")
theme_set(theme_classic(base_size = 11) + theme(legend.position = "bottom"))
style <- scale_colour_manual(values = methods)
save_plot <- function(plot, name, w = 8, h = 5) {
  ggsave(file.path(output, paste0(name, ".pdf")), plot, width = w, height = h)
}
save_plot(ggplot(reliability, aes(safety, pass, colour = method)) +
  geom_hline(yintercept = .9, linetype = "dashed", colour = "grey55") +
  geom_line() + geom_point() + geom_errorbar(aes(ymin = lower, ymax = upper), width = .07) +
  style + scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1)) +
  labs(x = "Safety multiplier", y = "Recovery of all environmental transformations", colour = NULL,
       caption = "Random fits only. Cases can differ by method and multiplier."),
  "fig-reliability")
comparison <- subset(random, is.finite(first_passing_tested_budget))
if (nrow(comparison)) save_plot(
  ggplot(comparison, aes(budget, first_passing_tested_budget, colour = method)) +
    geom_abline(linetype = "dashed", colour = "grey55") +
    geom_point(alpha = .35, size = 1.1) +
    scale_x_log10(labels = scales::label_comma()) + scale_y_log10(labels = scales::label_comma()) +
    facet_wrap(vars(order), labeller = label_both) + style +
    labs(x = "Recommended combinations", y = "First passing tested random budget", colour = NULL),
  "fig-budget-agreement")
x <- unique(random[c("id", "order", "budget", "repetition", "max_error")])
save_plot(ggplot(x, aes(budget, max_error)) +
  geom_hline(yintercept = .05, linetype = "dashed", colour = "grey55") +
  geom_point(alpha = .35, colour = "#32788E") +
  scale_x_log10(labels = scales::label_comma()) + facet_wrap(vars(order), labeller = label_both) +
  labs(x = "Sampled combinations", y = "Maximum absolute error (logits)"),
  "fig-transformation-error")
save_plot(ggplot(by_order, aes(safety, scenario, fill = pass)) +
  geom_tile() + facet_grid(method ~ order) +
  scale_fill_gradient(limits = c(0, 1), low = "#EAE8F1", high = "#32788E",
    labels = scales::label_percent()) +
  labs(x = "Safety multiplier", y = "Simulation scenario", fill = "Recovery"),
  "fig-scenarios", 10, 7)

message(length(results), "/", length(plans), " conditions checkpointed.")
# Require complete accounting, then choose the lowest mean evaluated budget
# among calibrations meeting the target without unresolved random candidates.
if (cohort == "development" && length(results) == length(plans)) {
  coverage <- bind(lapply(results, function(r) cbind(r$budgets, reference = r$reference$status)))
  possible <- aggregate(status ~ method + safety, coverage, length)
  counts <- aggregate(as.integer(status == "feasible" &
    reference %in% c("exact", "approximate")) ~ method + safety, coverage, sum)
  names(counts)[3L] <- "resolved"
  names(possible)[3L] <- "planned"
  decisions <- Reduce(merge, list(possible, counts, reliability))
  eligible <- subset(decisions, pass >= .9 & resolved == planned)
  archive(decisions, "calibration-decisions")
  if (nrow(eligible)) {
    chosen <- eligible[order(eligible$median_budget, -eligible$pass), ][1L, ]
    saveRDS(chosen[c("method", "safety")], file.path(store, "frozen.rds"))
  }
}
