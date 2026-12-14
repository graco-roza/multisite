# Rscript report.R CHECKPOINTS development|validation|empirical OUTPUT
library(ggplot2)
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
store <- args[1L]
cohort <- args[2L]
output <- args[3L]
dir.create(output, recursive = TRUE, showWarnings = FALSE)
paths <- function(stage) list.files(store, paste0("^", cohort, "-.*-", stage, "\\.rds$"),
                                    full.names = TRUE)
pilots <- lapply(paths("pilot"), readRDS)
results <- lapply(paths("result"), readRDS)
table_file <- function(x, name) if (!is.null(x)) {
  write.csv(x, file.path(output, paste0(name, ".csv")), row.names = FALSE)
}
bind <- function(xs) do.call(rbind, xs)
tag <- function(case, d) {
  if (is.null(d) || !nrow(d)) return(NULL)
  head <- case[rep(1L, nrow(d)), , drop = FALSE]
  rownames(head) <- NULL
  cbind(head, d[setdiff(names(d), names(head))])
}
forecasts <- bind(lapply(pilots, function(p) bind(Map(function(info, key) {
  tag(p$case, cbind(info$summary, key))
}, p$values, names(p$values)))))
intervals <- bind(lapply(pilots, function(p) bind(Map(function(info, key) {
  if (!is.null(info$support)) tag(p$case, cbind(info$support, key,
                               support_level = info$summary$support_level, error = info$summary$error))
}, p$values, names(p$values)))))
masses <- bind(lapply(results, function(r) tag(r$case, r$mass)))
fits <- bind(lapply(results, function(r) tag(r$case, r$results)))
predict <- bind(lapply(results, function(r) tag(r$case, r$prediction_checks)))
references <- bind(lapply(results, function(r) {
  paths <- list.files(file.path(store, "fits", r$case$id),
    pattern = "^(exact|reference-.*)[.]rds$", full.names = TRUE)
  seconds <- sum(vapply(paths, function(path) readRDS(path)$seconds, numeric(1L)))
  tag(r$case, cbind(as.data.frame(r$reference), status = r$reference_status,
                     reference_fit_seconds = seconds))
}))
table_file(forecasts, "forecasts")
table_file(intervals, "intervals")
table_file(masses, "realised-support")
table_file(fits, "nested-fits")
table_file(predict, "prediction-derivative")
table_file(references, "references")
if (is.null(forecasts)) quit(save = "no")

theme_set(theme_classic(base_size = 11) + theme(legend.position = "bottom"))
palette <- c(full = "#525252", supported = "#438B79", prediction = "#32788E")
save <- function(name, plot, width = 8.5, height = 5) {
  ggsave(file.path(output, paste0(name, ".pdf")), plot, width = width, height = height)
}
space <- bind(lapply(pilots, function(p) {
  if (is.null(p$audit_space) || !"E1_position" %in% names(p$audit_space)) return(NULL)
  tag(p$case, data.frame(effect = rep(c("Position", "Spread"), each = nrow(p$audit_space)),
                         value = c(p$audit_space$E1_position, p$audit_space$E1_spread)))
}))
if (!is.null(space)) {
  save("fig-position-spread-distributions",
    ggplot(space, aes(factor(order), value, fill = effect)) +
      geom_violin(scale = "width", trim = TRUE, colour = NA, alpha = .6) +
      facet_grid(effect ~ scenario, scales = "free_y") +
      scale_fill_manual(values = c(Position = "#B7789B", Spread = "#32788E"), guide = "none") +
      labs(x = "Zeta order", y = "Combination-level E1"))
}
if (!is.null(intervals)) {
  panel <- subset(intervals, predictor == "E1" & error == "maximum")
  panel <- aggregate(cbind(lower, upper) ~ scenario + order + effect + support_level, panel, median)
  save("fig-supported-intervals", ggplot(panel, aes(factor(order), (lower + upper) / 2,
                                                    colour = factor(support_level))) +
    geom_linerange(aes(ymin = lower, ymax = upper), position = position_dodge(.5), linewidth = .8) +
    facet_grid(effect ~ scenario, scales = "free_y") +
    scale_colour_manual(values = c("#32788E", "#438B79", "#B7789B")) +
    labs(x = "Zeta order", y = "Median E1 support interval", colour = "Central mass"))
}
forecasts$variant <- ifelse(forecasts$target == "supported",
                            paste(forecasts$target, forecasts$support_level, forecasts$error),
                            paste(forecasts$target, forecasts$error))
save("fig-recommended-budgets",
  ggplot(forecasts, aes(factor(order), recommended_sets, colour = target)) +
    geom_boxplot(outlier.alpha = .25) + facet_wrap(vars(variant), ncol = 3) +
    scale_colour_manual(values = palette, guide = "none") + scale_y_log10(labels = scales::label_comma()) +
    labs(x = "Zeta order", y = "Forecast draws before exact enumeration"), 10, 8)
save("fig-diagnostic-cost",
  ggplot(forecasts, aes(factor(order), runtime_seconds, colour = target)) +
    geom_boxplot(outlier.alpha = .3) + scale_colour_manual(values = palette) +
    labs(x = "Zeta order", y = "Diagnostic elapsed seconds", colour = "Precision target"))
if (is.null(fits)) quit(save = "no")
runs <- subset(fits, !exact)
chosen <- subset(runs, budget == recommended)
if (nrow(chosen)) {
  conditions <- aggregate(pass ~ scenario + replicate + order + key, chosen, mean)
  groups <- split(conditions, interaction(conditions$order, conditions$key, drop = TRUE))
  reliability <- bind(lapply(groups, function(g) {
    interval <- if (nrow(g) > 1L) withr::with_seed(319L, quantile(
      replicate(2000L, mean(sample(g$pass, nrow(g), replace = TRUE))), c(.025, .975))) else
        c(NA_real_, NA_real_)
    data.frame(order = g$order[1L], key = g$key[1L], communities = nrow(g),
               recovery = mean(g$pass), lower = interval[1L], upper = interval[2L])
  }))
  table_file(reliability, "random-reliability")
  save("fig-random-reliability", ggplot(reliability, aes(factor(order), recovery, colour = key)) +
    geom_hline(yintercept = .9, linetype = "dashed", colour = "grey50") +
    geom_point(size = 2) + geom_errorbar(aes(ymin = lower, ymax = upper), width = .12, na.rm = TRUE) +
    scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1)) + facet_wrap(vars(key)) +
    labs(x = "Zeta order", y = "Random-fit recovery", colour = NULL) +
    theme(legend.position = "none"), 10, 8)
}
s <- subset(chosen, grepl("^supported", key))
if (nrow(s)) {
  curves <- rbind(transform(s, scope = "Inside", value = error),
                  transform(s, scope = "Outside", value = outside_max),
                  transform(s, scope = "Full site gradient", value = full_max))
  save("fig-recovery-in-and-out",
    ggplot(curves, aes(scope, value, colour = scope)) +
      geom_hline(yintercept = .05, linetype = "dashed", colour = "grey50") +
      geom_boxplot(outlier.alpha = .25) + facet_grid(order ~ key, scales = "free_x") +
      scale_colour_manual(values = c(Inside = "#438B79", Outside = "#B7789B",
                                     "Full site gradient" = "#525252"), guide = "none") +
      labs(x = NULL, y = "Transformation error (logits)") +
      theme(axis.text.x = element_text(angle = 25, hjust = 1)), 12, 6)
}
if (nrow(runs)) {
  pr <- unique(runs[c("id", "order", "budget", "repetition", "prediction_RMSE", "prediction_max")])
  q <- rbind(transform(pr, metric = "Maximum", value = prediction_max),
             transform(pr, metric = "RMS", value = prediction_RMSE))
  save("fig-prediction-error", ggplot(q, aes(budget, value, colour = metric)) +
    geom_hline(yintercept = .05, linetype = "dashed", colour = "grey55") +
    geom_point(alpha = .55) + scale_colour_manual(values = c(Maximum = "#B7789B", RMS = "#32788E")) +
    scale_x_log10(labels = scales::label_comma()) + facet_wrap(vars(order), labeller = label_both) +
    labs(x = "Sampled combinations", y = "Absolute response-scale error", colour = NULL))
}
message(length(pilots), " pilot conditions and ", length(results), " fitted conditions.")
