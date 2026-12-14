read_cohort <- function(cohort) {
  paths <- list.files(checkpoint, pattern = paste0("^", cohort, "-.*[.]rds$"), full.names = TRUE)
  stopifnot(length(paths) == 60L)
  lapply(paths, readRDS)
}
attach_id <- function(entry, value) {
  if (is.null(value) || !nrow(value)) return(NULL)
  id <- entry$id[setdiff(names(entry$id), names(value))]
  cbind(id[rep(1L, nrow(value)), , drop = FALSE], value)
}
collect <- function(entries, field) {
  do.call(rbind, lapply(entries, function(entry) attach_id(entry, entry[[field]])))
}
scheduled <- function(entry) {
  grid <- entry$grid
  d <- lapply(seq_len(nrow(grid)), function(j) {
    row <- grid[j, ]
    m <- row$actual
    matches <- if (is.finite(m) && !is.null(entry$fits)) subset(entry$fits, budget == m)
    adjudicable <- row$status == "eligible" && !is.null(matches) && nrow(matches) > 0
    data.frame(row, attempted = if (is.null(matches)) 0 else nrow(matches),
               pass_rate = if (adjudicable) mean(matches$pass) else NA_real_)
  })
  attach_id(entry, do.call(rbind, d))
}

cluster_rate <- function(pass, id) {
  valid <- is.finite(pass)
  if (!any(valid)) return(c(rate = NA_real_, lower = NA_real_, upper = NA_real_, communities = 0))
  values <- tapply(pass[valid], as.character(id[valid]), mean)
  n <- length(values)
  p <- mean(values)
  z <- stats::qnorm(.975)
  d <- 1 + z^2 / n
  middle <- (p + z^2 / (2 * n)) / d
  width <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
  c(rate = p, lower = max(0, middle - width), upper = min(1, middle + width), communities = n)
}
group_id <- function(d) interaction(d$scenario, d$community, drop = TRUE)
reliability <- function(entries) {
  grid <- do.call(rbind, lapply(entries, scheduled))
  do.call(rbind, lapply(split(grid, list(grid$cohort, grid$order, grid$multiplier), drop = TRUE), function(d) {
    all <- cluster_rate(d$pass_rate, group_id(d))
    random <- cluster_rate(d$pass_rate[!d$exact], group_id(d)[!d$exact])
    names(random) <- paste0("random_", names(random))
    cbind(d[1L, c("cohort", "order", "multiplier")],
          as.data.frame(as.list(c(all, random))),
          adjudicable = sum(is.finite(d$pass_rate)),
          exact_cases = sum(is.finite(d$pass_rate) & d$exact),
          random_cases = sum(is.finite(d$pass_rate) & !d$exact),
          reference_unresolved = sum(d$status == "reference_unresolved"),
          computationally_unresolved = sum(d$status == "computationally_unresolved"),
          diagnostic_unresolved = sum(d$status == "diagnostic_unresolved"))
  }))
}

development <- read_cohort("development")
if (stage == "calibrate") {
  by_budget <- do.call(rbind, lapply(multipliers, function(m) {
    d <- subset(do.call(rbind, lapply(development, scheduled)), multiplier == m)
    a <- cluster_rate(d$pass_rate, group_id(d))
    r <- cluster_rate(d$pass_rate[!d$exact], group_id(d)[!d$exact])
    names(r) <- paste0("random_", names(r))
    cbind(data.frame(multiplier = m, safety = baseline_safety * m,
                     adjudicable = sum(is.finite(d$pass_rate)),
                     random_cases = sum(is.finite(d$pass_rate) & !d$exact)),
          as.data.frame(as.list(c(a, r))))
  }))
  same_support <- by_budget$adjudicable >= by_budget$adjudicable[by_budget$multiplier == 1]
  supported <- with(by_budget, same_support & rate >= .90 &
                      is.finite(random_rate) & random_rate >= .90)
  choice <- if (any(supported)) min(by_budget$multiplier[supported]) else 1
  by_budget$selected <- by_budget$multiplier == choice
  write_csv(by_budget, "calibration")
  write_checkpoint(list(safety = baseline_safety * choice, candidate = choice,
                        criterion_met = any(supported)), calibration_path)
  print(by_budget)
} else {
  library(ggplot2)
  library(patchwork)
  independent <- read_cohort("independent")
  entries <- c(development, independent)
  write_csv(reliability(entries), "reliability")
  for (cohort in c("development", "independent")) {
    subset_of <- if (cohort == "development") development else independent
    for (field in c("design", "terms", "pilots", "grid", "fits", "effects", "references")) {
      write_csv(collect(subset_of, field), paste(cohort, field, sep = "-"))
    }
    one_per_community <- Filter(function(r) r$id$order == 2, subset_of)
    for (field in c("ecology", "richness")) {
      write_csv(collect(one_per_community, field), paste(cohort, field, sep = "-"))
    }
  }

  order_label <- function(k) factor(paste("Order", k), levels = paste("Order", c(2, 3, 6)))
  cohort_label <- function(stage) factor(stage, levels = c("development", "independent"),
                                         labels = c("Development", "Independent"))
  colours <- setNames(c("#32788E", "#438B79", "#B7789B"), paste("Order", c(2, 3, 6)))
  stages <- c(Development = "#438B79", Independent = "#B7789B")
  theme_set(theme_classic(base_size = 11) +
              theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                    legend.position = "bottom", plot.caption = element_text(hjust = 0)))
  rates <- reliability(entries)
  rates$stage <- cohort_label(rates$cohort)
  rates$zeta <- order_label(rates$order)
  curves <- subset(rates, is.finite(random_rate))
  empty_panels <- data.frame(
    zeta = order_label(c(2, 6)), x = .32, y = .49,
    label = c("Exact comparisons only", "No resolved references")
  )
  fig1 <- ggplot(curves, aes(multiplier, random_rate, colour = stage)) +
    geom_text(data = empty_panels, aes(x, y, label = label), inherit.aes = FALSE,
              colour = "grey35", size = 3.2) +
    geom_hline(yintercept = .90, linetype = "dashed", colour = "grey50") +
    geom_vline(xintercept = 1, linetype = "dotted", colour = "grey50") +
    geom_line(linewidth = .75) +
    geom_pointrange(aes(ymin = random_lower, ymax = random_upper), size = .35) +
    geom_text(aes(label = random_communities), vjust = -1.1, size = 3, show.legend = FALSE) +
    facet_wrap(vars(zeta), drop = FALSE) +
    scale_x_log10(breaks = multipliers) +
    scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1.06)) +
    scale_colour_manual(values = stages) +
    labs(x = "Random draws / recommended budget", y = "Proportion meeting effect tolerance",
         colour = NULL,
         caption = paste("Numbers give independent simulation communities. Ranges are approximate cluster-level intervals.",
                         "Exact comparisons and unresolved references are tabulated separately.", sep = "\n"))
  ggsave(file.path(output, "fig-reliability.pdf"), fig1, width = 10, height = 4.7, device = grDevices::cairo_pdf)

  recovery <- do.call(rbind, lapply(entries, function(r) {
    grid <- scheduled(r)
    passed <- subset(grid, !is.na(pass_rate) & pass_rate >= .90)
    first <- if (nrow(passed)) passed[which.min(passed$actual), ] else NULL
    cbind(r$id, recommended = r$design$recommended_sets,
          sufficient = if (is.null(first)) NA_real_ else first$actual,
          sufficient_exact = if (is.null(first)) NA else first$exact,
          reference = r$design$reference_status,
          diagnostic_seconds = r$design$runtime_seconds,
          gradient_strength = r$design$gradient_strength,
          response_mean = r$design$response_mean, sharing_fraction = r$design$sharing_fraction,
          information_condition = r$design$condition_number,
          collinearity = r$design$collinearity)
  }))
  write_csv(recovery, "budget-recovery")
  working <- collect(independent, "working_probability")
  if (!is.null(working)) {
    working$sd_ratio <- sqrt(working$intercept_variance / working$fitted_probability_variance)
    write_csv(working, "working-probability-check")
  }
  recovery$stage <- cohort_label(recovery$cohort)
  recovery$zeta <- order_label(recovery$order)
  observed <- subset(recovery, is.finite(sufficient) & is.finite(recommended))
  absent <- subset(recovery, !is.finite(sufficient))
  counts <- aggregate(rep(1L, nrow(recovery)), recovery[c("stage", "zeta", "reference")], sum)
  names(counts)[4L] <- "conditions"
  fig2a <- ggplot(observed, aes(recommended, sufficient, colour = zeta, shape = scenario)) +
    geom_abline(linetype = "dashed", colour = "grey50") +
    geom_point(size = 2.4, alpha = .8) +
    facet_wrap(vars(stage)) +
    scale_x_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
    scale_y_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
    scale_colour_manual(values = colours, drop = FALSE) +
    labs(x = "Recommended uniform draws", y = "Smallest tested sufficient budget",
         colour = "Zeta order", shape = "Scenario")
  fig2b <- ggplot(counts, aes(zeta, conditions, fill = reference)) +
    geom_col(width = .58) + facet_wrap(vars(stage)) +
    scale_fill_manual(values = c(exact = "#32788E", approximate = "#438B79",
                                  reference_unresolved = "grey65"),
                      labels = c(exact = "Exact reference", approximate = "Approximate reference",
                                 reference_unresolved = "Unresolved reference"), drop = FALSE) +
    labs(x = NULL, y = "Conditions", fill = NULL,
         caption = sprintf("%d conditions had no resolved sufficient budget and are absent from the log–log panel.",
                           nrow(absent)))
  ggsave(file.path(output, "fig-budget-recovery.pdf"), fig2a / fig2b,
         width = 10, height = 7.3, device = grDevices::cairo_pdf)

  errors <- do.call(rbind, lapply(entries, function(r) {
    if (is.null(r$fits)) return(NULL)
    observed <- subset(r$fits, !exact & is.finite(max_error) & !is.na(pass))
    if (!nrow(observed)) return(NULL)
    attach_id(r, cbind(observed, ratio = observed$budget / r$design$recommended_sets))
  }))
  errors$stage <- cohort_label(errors$cohort)
  errors$zeta <- order_label(errors$order)
  d <- rbind(transform(errors, effect = "Position", error = max_position_error),
             transform(errors, effect = "Spread", error = max_spread_error))
  fig3 <- ggplot(d, aes(ratio, error, colour = zeta)) +
    geom_hline(yintercept = tolerance, linetype = "dashed", colour = "grey45") +
    geom_vline(xintercept = 1, linetype = "dotted", colour = "grey45") +
    geom_point(alpha = .65, size = 1.9) +
    facet_grid(effect ~ stage) +
    scale_x_log10(breaks = multipliers) +
    scale_colour_manual(values = colours, drop = FALSE) +
    labs(x = "Random draws / recommended budget", y = "Maximum absolute error (logit scale)",
         colour = "Zeta order", caption = "Only random fits with resolved references contribute to this figure.")
  ggsave(file.path(output, "fig-effect-error.pdf"), fig3, width = 9, height = 6, device = grDevices::cairo_pdf)

  costs <- do.call(rbind, lapply(entries, function(r) {
    wanted <- r$grid[r$grid$multiplier == 1, ]
    if (!is.finite(wanted$actual) || is.null(r$fits)) return(NULL)
    m <- subset(r$fits, budget == wanted$actual)
    if (!nrow(m)) return(NULL)
    attach_id(r, data.frame(diagnostic = r$design$runtime_seconds, fit = median(m$fit_seconds),
                             exact = wanted$exact, budget = wanted$actual))
  }))
  write_csv(costs, "recommended-runtime")
  diagnostics <- rbind(collect(development, "design"), collect(independent, "design"))
  runtime <- do.call(rbind, lapply(split(diagnostics, list(diagnostics$cohort, diagnostics$order)), function(x) {
    available <- costs[costs$cohort == x$cohort[1L] & costs$order == x$order[1L], ]
    data.frame(cohort = x$cohort[1L], order = x$order[1L],
               median_diagnostic_seconds = median(x$runtime_seconds),
               median_recommended_fit_seconds = median(available$fit),
               conditions_with_recommended_fit = nrow(available),
               cumulative_condition_seconds = sum(x$total_seconds))
  }))
  write_csv(runtime, "runtime-summary")
  costs$stage <- cohort_label(costs$cohort)
  costs$zeta <- order_label(costs$order)
  fig4 <- ggplot(costs, aes(pmax(diagnostic, .001), pmax(fit, .001), colour = zeta, shape = exact)) +
    geom_abline(linetype = "dashed", colour = "grey50") +
    geom_point(alpha = .72, size = 2.4) +
    facet_wrap(vars(stage)) +
    scale_x_log10() + scale_y_log10() +
    scale_colour_manual(values = colours, drop = FALSE) +
    scale_shape_manual(values = c(`TRUE` = 17, `FALSE` = 16),
                       labels = c("Random sample", "Exact enumeration")) +
    labs(x = "Diagnostic elapsed seconds", y = "Elapsed seconds for one fit",
         colour = "Zeta order", shape = NULL,
         caption = "Random fit times use the median of independent combination repetitions at the budget.")
  ggsave(file.path(output, "fig-runtime.pdf"), fig4, width = 9, height = 4.7, device = grDevices::cairo_pdf)

  # A descriptive check of forecast errors in random fits with resolved references.
  med <- aggregate(max_error ~ cohort + scenario + community + order + budget + ratio, errors, median)
  attributes <- recovery[c("cohort", "scenario", "community", "order", "gradient_strength",
                            "collinearity", "information_condition", "response_mean", "sharing_fraction")]
  med <- merge(med, attributes)
  med$scaled_error <- med$max_error * sqrt(med$ratio)
  write_csv(med, "gradient-and-information-check")
}
