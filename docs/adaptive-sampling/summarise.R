args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
raw <- args[1L]
out <- args[2L]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
library(multisite)
library(ggplot2)

read_tables <- function(pattern) {
  paths <- list.files(raw, pattern = pattern, full.names = TRUE)
  if (!length(paths)) stop("No files for ", pattern)
  do.call(rbind, lapply(paths, read.csv))
}
write_result <- function(x, filename) {
  write.csv(x, file.path(out, paste0(filename, ".csv")), row.names = FALSE, na = "")
}
plans <- read_tables("^plan-[0-9]+-[0-9]+[.]csv$")
plans$key <- sprintf("%s-%.0f", plans$engine, plans$size)
calibrated <- grepl("^calibration_fresh_", plans$case)
plans$case[calibrated] <- sprintf("calibration_fresh_%.0f", plans$size[calibrated])
calibration <- read_tables("^calibration-[0-9]+-[0-9]+[.]csv$")
selection <- read_tables("^selection-[0-9]+-[0-9]+[.]csv$")
history <- read_tables("^history-[0-9]+-[0-9]+[.]csv$")
resources <- read_tables("[.]resources[.]csv$")
write_result(calibration, "epa-calibration")
write_result(selection, "epa-selection")
write_result(history, "epa-history")
write_result(resources, "epa-resources")
paths <- list.files(raw, pattern = "^fit-.*[.]rds$", full.names = TRUE)
fits <- lapply(paths, readRDS)
names(fits) <- sub("^fit-(.*)[.]rds$", "\\1", basename(paths))
cases <- lapply(seq_len(nrow(plans)), function(i) {
  item <- plans[i, ]
  key <- with(item, paste(split, order, key, sep = "-"))
  result <- fits[[key]]
  if (is.null(result)) stop("Missing benchmark fit ", key)
  metadata <- data.frame(item, result$info[, setdiff(names(result$info),
                                                   c("split", "order", "engine", "budget"))])
  resource_key <- with(item, sprintf("fit-%d-%d-%.0f-%s", split, order, size, engine))
  peak <- resources$peak_rss_bytes[resources$job == resource_key]
  metadata$peak_rss_bytes <- peak
  baseline <- plans[plans$case == "fixed_300000" & plans$order == item$order &
                      plans$split == item$split, ]
  ref <- fits[[with(baseline, paste(split, order, key, sep = "-"))]]

  # Stability is a descriptive paired change from the largest fixed sample.
  coefficient_delta <- merge(result$coefficients, ref$coefficients, by = c("fit", "term"))
  coefficient_delta$delta <- coefficient_delta$value.x - coefficient_delta$value.y
  coefficient_stability <- aggregate(delta^2 ~ fit, coefficient_delta, mean)
  names(coefficient_stability)[2L] <- "coefficient_rms_difference"
  coefficient_stability[[2L]] <- sqrt(coefficient_stability[[2L]])
  spline_delta <- merge(result$spline_contributions, ref$spline_contributions,
                         by = c("fit", "predictor", "term", "row"))
  spline_delta$delta <- spline_delta$value.x - spline_delta$value.y
  spline_stability <- aggregate(delta^2 ~ fit + predictor + term, spline_delta, mean)
  names(spline_stability)[4L] <- "spline_rms_difference"
  spline_stability[[4L]] <- sqrt(spline_stability[[4L]])
  list(scores = data.frame(metadata, result$scores, row.names = NULL),
       importance = data.frame(item, result$importance, row.names = NULL),
       coefficients = data.frame(item, result$coefficients, row.names = NULL),
       coefficients_stability = data.frame(item, coefficient_stability, row.names = NULL),
       splines_stability = data.frame(item, spline_stability, row.names = NULL))
})
collect <- function(name) do.call(rbind, lapply(cases, "[[", name))
scores <- collect("scores")
importance <- collect("importance")
coef <- collect("coefficients")
coef_stability <- collect("coefficients_stability")
spline_stability <- collect("splines_stability")
write_result(scores, "epa-model-scores")
write_result(importance, "epa-validation-importance")
write_result(coef, "epa-coefficients")
write_result(coef_stability, "epa-coefficient-stability")
write_result(spline_stability, "epa-spline-stability")
issues <- subset(scores, !converged | !is.finite(validation_D2))
write_result(issues, "epa-model-issues")

source_palette <- c("adaptive_uniform" = "#226866", "nondecreasing_uniform" = "#AE7336",
                    "space_filling" = "#5083B1")
strategy_labels <- c("adaptive_uniform" = "Adaptive uniform",
                     "nondecreasing_uniform" = "Nondecreasing minimum",
                     "space_filling" = "Space-filling benchmark")
has_multiple <- function(groups) duplicated(groups) | duplicated(groups, fromLast = TRUE)
history_lines <- history[has_multiple(with(history, interaction(split, order, strategy))), ]
ggsave(file.path(out, "epa-combination-coverage.png"),
  ggplot(history, aes(n_sets, coverage, colour = strategy, group = interaction(split, strategy))) +
    geom_hline(yintercept = .95, colour = "grey55", linetype = "dashed") +
    geom_line(data = history_lines, alpha = .7) + geom_point(size = 1.4) +
    scale_x_log10(labels = scales::label_number(scale = 1e-3, suffix = "k"),
                  breaks = c(3000, 10000, 30000, 100000, 300000)) +
    scale_y_continuous(labels = scales::label_percent()) +
    scale_colour_manual(values = source_palette, labels = strategy_labels) +
    facet_wrap(~order, labeller = label_both) +
    labs(x = "Training combinations (log scale)", y = "Reference coverage", colour = NULL) +
    multisite:::.multisite_theme() +
    theme(panel.spacing.x = grid::unit(6, "mm")),
  width = 8.5, height = 5, dpi = 180, bg = "white")

scores$component <- factor(scores$component, levels = c("total", "occupancy", "heterogeneity"))
fixed <- subset(scores, grepl("^fixed_", case))
fixed <- fixed[!duplicated(fixed[c("split", "order", "size", "model", "component")]), ]
fixed_lines <- fixed[has_multiple(with(fixed, interaction(split, order, model, component))), ]
adaptive <- subset(scores, case %in% c("adaptive_fresh", "nondecreasing_fresh"))
performance <- ggplot(fixed, aes(size, validation_D2)) +
  geom_hline(yintercept = 0, linewidth = .3, colour = "grey70") +
  geom_line(data = fixed_lines, aes(group = interaction(split, model)), alpha = .45, colour = "#226866") +
  geom_point(size = 1, alpha = .45, colour = "#226866") +
  geom_point(data = adaptive, aes(shape = case), colour = "#AE7336") +
  facet_grid(component ~ order, scales = "free_y",
             labeller = labeller(order = label_both, component = as_labeller(c(
               total = "Total", occupancy = "Occupancy", heterogeneity = "Heterogeneity"
             )))) +
  scale_x_log10(labels = scales::label_number(scale = 1e-3, suffix = "k"),
                breaks = c(3000, 10000, 30000, 100000, 300000)) +
  scale_shape_manual(values = c(1, 17), labels = c("Adaptive fresh", "Nondecreasing fresh")) +
  labs(x = "Training combinations (log scale)", y = "Validation explained deviance", shape = NULL) +
  multisite:::.multisite_theme() +
  theme(panel.spacing.x = grid::unit(5, "mm"))
ggsave(file.path(out, "epa-validation.png"), performance, width = 9, height = 6.5,
       dpi = 180, bg = "white")

median_budget <- aggregate(budget ~ tolerance + target + order, calibration, median)
calibration$at_cap <- calibration$termination == "maximum_budget"
at_cap <- aggregate(at_cap ~ tolerance + target + order, calibration, all)
median_budget <- merge(median_budget, at_cap, by = c("tolerance", "target", "order"))
median_budget$label <- scales::label_number(big.mark = ",")(median_budget$budget)
median_budget$label[median_budget$at_cap] <- paste0(median_budget$label[median_budget$at_cap], "\n(cap)")
median_budget$target_label <- scales::label_percent()(median_budget$target)
ggsave(file.path(out, "epa-calibration.png"),
  ggplot(median_budget, aes(factor(tolerance), factor(target_label), fill = budget)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = label), size = 3.2) +
    scale_fill_gradient(low = "#F2F6F4", high = "#6FABA5",
                        labels = scales::label_number(scale = 1e-3, suffix = "k"),
                        guide = guide_colourbar(barwidth = grid::unit(45, "mm"))) +
    facet_wrap(~order, labeller = label_both) +
    labs(x = "RMS tolerance", y = "Coverage target", fill = "Median budget") +
    multisite:::.multisite_theme(),
  width = 8, height = 5, dpi = 180, bg = "white")

data(epa_lakes)
sites <- site_coverage_curve(log10(epa_lakes$environment[c("TP", "TN", "Chla")]), seed = 115)
write_result(sites, "epa-site-coverage")
ggsave(file.path(out, "epa-site-coverage.png"),
  ggplot(sites, aes(n_sites, coverage, group = replicate)) +
    geom_hline(yintercept = .95, linetype = "dashed", colour = "grey55") +
    geom_line(alpha = .25, colour = "#226866") +
    geom_point(alpha = .3, colour = "#226866", size = 1) +
    scale_x_log10() + scale_y_continuous(labels = scales::label_percent()) +
    labs(x = "Sites in subset (log scale)", y = "Coverage of observed environmental space") +
    multisite:::.multisite_theme(), width = 7, height = 4, dpi = 180, bg = "white")
