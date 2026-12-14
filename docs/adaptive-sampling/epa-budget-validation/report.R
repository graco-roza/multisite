library(ggplot2)
library(patchwork)

files <- list.files(checkpoints, pattern = "^fit-.*[.]rds$", full.names = TRUE)
stopifnot(length(files) > 0L)
results <- lapply(files, readRDS)
bind_rows <- function(x) do.call(rbind, x)
metadata <- function(x) {
  data.frame(order = x$order, budget = x$budget, replicate = x$replicate, exact = x$exact)
}
value <- function(x, field, fallback = NA_real_) {
  if (is.null(x[[field]])) fallback else x[[field]]
}
metric_row <- function(x, name) {
  d <- x$scores[[name]]
  keys <- c("D2", "RMSE", "mean_prediction", "response_mean", "null_deviance")
  if (is.null(d)) d <- setNames(rep(NA_real_, length(keys)), keys)
  names(d) <- paste(name, names(d), sep = "_")
  as.data.frame(as.list(d))
}

performance <- bind_rows(lapply(results, function(x) {
  cbind(metadata(x), converged = x$converged,
        metric_row(x, "common"), metric_row(x, "training"), metric_row(x, "evaluation_small"))
}))
convergence <- bind_rows(lapply(results, function(x) {
  cbind(metadata(x), status = x$status, converged = x$converged, finite = x$finite,
        constant = value(x, "constant", NA), projected_gradient = value(x, "projected_gradient"),
        warnings = paste(x$warnings, collapse = " | "), error = value(x, "error", ""))
}))
runtime <- bind_rows(lapply(results, function(x) {
  cbind(metadata(x), stage = "model", fitting_seconds = value(x, "fitting_seconds"),
        preparation_seconds = value(x, "preparation_seconds"),
        scoring_seconds = value(x, "scoring_seconds"), total_seconds = x$total_seconds)
}))
runtime <- rbind(runtime, data.frame(
  order = plan_table$order, budget = plan_table$n_sets, replicate = NA_integer_, exact = FALSE,
  stage = "diagnostic", fitting_seconds = NA_real_, preparation_seconds = NA_real_,
  scoring_seconds = NA_real_, total_seconds = plan_table$diagnostic_seconds
))

sort_records <- function(d) d[order(d$order, d$budget, d$replicate), , drop = FALSE]
write_csv(sort_records(performance), "model-performance")
write_csv(sort_records(convergence), "convergence")
write_csv(sort_records(runtime), "runtime")

usable <- Filter(function(x) isTRUE(x$converged) && !isTRUE(x$constant) &&
                   !is.null(x$effects), results)
reference_budgets <- setNames(vapply(orders, function(k) {
  eligible <- Filter(function(x) x$order == k, usable)
  if (length(eligible)) max(vapply(eligible, `[[`, numeric(1L), "budget")) else NA_real_
}, numeric(1L)), orders)

assessment <- subset(performance, order > 2L & is.finite(evaluation_small_D2))
assessment <- transform(assessment, D2_difference = common_D2 - evaluation_small_D2,
                        RMSE_difference = common_RMSE - evaluation_small_RMSE,
                        mean_prediction_difference = common_mean_prediction - evaluation_small_mean_prediction)
assessment <- bind_rows(lapply(split(assessment, assessment$order), function(d) {
  ref <- subset(d, budget == reference_budgets[[as.character(d$order[1L])]] & converged)
  transform(d[c("order", "budget", "replicate", "D2_difference", "RMSE_difference",
                "mean_prediction_difference")],
            D2_contrast_difference = d$D2_difference - mean(ref$D2_difference),
            RMSE_contrast_difference = d$RMSE_difference - mean(ref$RMSE_difference))
}))
write_csv(assessment, "evaluation-size-sensitivity")

stability <- lapply(orders, function(k) {
  eligible <- Filter(function(x) x$order == k, usable)
  if (!length(eligible)) return(NULL)
  reference_budget <- reference_budgets[[as.character(k)]]
  reference <- Filter(function(x) x$budget == reference_budget, eligible)
  effect_reference <- function(table, column) {
    values <- lapply(reference, function(x) x$effects[[table]][[column]])
    rowMeans(do.call(cbind, values))
  }
  p_ref <- effect_reference("position", "estimate")
  s_ref <- effect_reference("spread", "transformation")
  changes <- lapply(eligible, function(x) {
    p <- x$effects$position
    s <- x$effects$spread
    stopifnot(identical(p$predictor, reference[[1L]]$effects$position$predictor),
              identical(s$predictor, reference[[1L]]$effects$spread$predictor),
              identical(s$gradient, reference[[1L]]$effects$spread$gradient))
    p$reference <- p_ref
    p$deviation <- p$estimate - p_ref
    p$sign_change <- sign(p$estimate) != sign(p_ref)
    position <- bind_rows(lapply(c("All predictors", p$predictor), function(pred) {
      rows <- if (pred == "All predictors") seq_len(nrow(p)) else which(p$predictor == pred)
      data.frame(predictor = pred,
                 estimate = if (length(rows) == 1L) p$estimate[rows] else NA_real_,
                 reference = if (length(rows) == 1L) p$reference[rows] else NA_real_,
                 rmse = sqrt(mean(p$deviation[rows]^2)),
                 max_abs_deviation = max(abs(p$deviation[rows])),
                 sign_change_fraction = mean(p$sign_change[rows]))
    }))
    s$deviation <- s$transformation - s_ref
    spread <- bind_rows(lapply(c("All environmental predictors", unique(s$predictor)), function(pred) {
      rows <- if (pred == "All environmental predictors") s$predictor != "Geographic distance" else
        s$predictor == pred
      data.frame(predictor = pred, rmse = sqrt(mean(s$deviation[rows]^2)),
                 max_abs_deviation = max(abs(s$deviation[rows])))
    }))
    list(position = cbind(metadata(x), reference_budget, reference_repetitions = length(reference), position),
         spread = cbind(metadata(x), reference_budget, reference_repetitions = length(reference), spread))
  })
  list(position = bind_rows(lapply(changes, `[[`, "position")),
       spread = bind_rows(lapply(changes, `[[`, "spread")))
})
position <- bind_rows(lapply(stability, `[[`, "position"))
spread <- bind_rows(lapply(stability, `[[`, "spread"))
write_csv(sort_records(position), "position-stability")
write_csv(sort_records(spread), "spread-stability")
sign_frequency <- aggregate(sign_change_fraction ~ order + budget + predictor,
                            position, FUN = mean)
write_csv(sign_frequency, "position-sign-frequency")

colours <- c("Order 2" = "#32788E", "Order 3" = "#438B79", "Order 6" = "#B7789B")
ordered <- function(x) factor(paste("Order", x), levels = names(colours))
theme_set(theme_classic(base_size = 11) +
            theme(strip.background = element_blank(), strip.text = element_text(face = "bold"),
                  legend.position = "bottom"))
markers <- rbind(
  data.frame(order = ordered(plan_table$order), budget = plan_table$n_sets, kind = "Starting budget"),
  data.frame(order = ordered(plan_table$order), budget = plan_table$estimated_uniform_sets,
             kind = "Estimated geometry budget")
)
markers <- markers[is.finite(markers$budget), ]
marker_scale <- scale_linetype_manual(values = c("Estimated geometry budget" = "dashed",
                                                 "Starting budget" = "dotted"), name = NULL)

summary_keys <- interaction(performance$order, performance$budget, drop = TRUE)
budget_summary <- bind_rows(lapply(split(performance, summary_keys), function(d) {
  k <- d$order[1L]
  m <- d$budget[1L]
  fits <- d[d$converged & is.finite(d$common_D2), ]
  p <- position[position$order == k & position$budget == m & position$predictor == "All predictors", ]
  h <- spread[spread$order == k & spread$budget == m & spread$predictor == "All environmental predictors", ]
  g <- spread[spread$order == k & spread$budget == m & spread$predictor == "Geographic distance", ]
  data.frame(
    order = k, budget = m, attempted = nrow(d), converged = sum(d$converged),
    median_common_D2 = median(fits$common_D2), median_common_RMSE = median(fits$common_RMSE),
    median_position_RMSE = median(p$rmse), median_spread_RMSE = median(h$rmse),
    median_geographic_RMSE = median(g$rmse), median_position_sign_change = median(p$sign_change_fraction)
  )
}))
write_csv(budget_summary[order(budget_summary$order, budget_summary$budget), ], "budget-summary")

by_budget <- function(d) split(d, list(d$order, d$budget, d$metric), drop = TRUE)
curves_plot <- function(d, metrics, caption) {
  d$order <- ordered(d$order)
  d$metric <- factor(d$metric, levels = metrics)
  good <- subset(d, converged & is.finite(value))
  middle <- bind_rows(lapply(by_budget(good), function(x) {
    data.frame(order = x$order[1], budget = x$budget[1], metric = x$metric[1],
               value = median(x$value), lower = min(x$value), upper = max(x$value))
  }))
  draws <- if (is.null(middle)) middle else {
    keys <- interaction(middle$order, middle$metric, drop = TRUE)
    middle[duplicated(keys) | duplicated(keys, fromLast = TRUE), ]
  }
  p <- ggplot(d, aes(budget, value, colour = order)) +
    geom_vline(data = markers, aes(xintercept = budget, linetype = kind), colour = "#555555") +
    geom_point(aes(shape = converged), size = 1.8, alpha = .60, na.rm = TRUE) +
    facet_wrap(vars(metric, order), ncol = 3, scales = "free", drop = FALSE) +
    scale_x_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
    scale_colour_manual(values = colours, guide = "none") +
    scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") +
    marker_scale + labs(x = "Fitting combinations", y = NULL, caption = caption) +
    theme(plot.caption = element_text(hjust = 0))
  if (!is.null(draws) && nrow(draws)) {
    p <- p +
      geom_ribbon(data = draws, aes(ymin = lower, ymax = upper, fill = order),
                  colour = NA, alpha = .15, show.legend = FALSE) +
      geom_line(data = draws, linewidth = .75) +
      scale_fill_manual(values = colours)
  }
  p
}

fit_data <- rbind(
  transform(performance, metric = "Explained deviance (D²)", value = common_D2),
  transform(performance, metric = "RMSE", value = common_RMSE)
)
fit_data <- fit_data[is.finite(fit_data$value), ]
fit_plot <- curves_plot(fit_data, c("Explained deviance (D²)", "RMSE"),
  "Fill shows the range of converged repetitions. Open points flag fits that did not converge. Order 6 has only a starting budget.")
ggsave(file.path(output, "fig-model-fit.pdf"), fit_plot, width = 11, height = 6.5,
       device = grDevices::cairo_pdf)

aggregate_stability <- function(d, predictor_name, metric_name) {
  rows <- d[d$predictor == predictor_name, ]
  transform(rows, metric = metric_name, value = rmse, converged = TRUE)
}
effect_data <- rbind(
  aggregate_stability(position, "All predictors", "Position coefficient RMSE")[
    c("order", "budget", "replicate", "metric", "value", "converged")],
  aggregate_stability(spread, "All environmental predictors", "Environmental spread RMSE")[
    c("order", "budget", "replicate", "metric", "value", "converged")]
)
effect_plot <- curves_plot(effect_data, c("Position coefficient RMSE", "Environmental spread RMSE"),
  "Reference equals the mean effect at the largest converged budget. At order 6 it is the mean of the starting fits.")
ggsave(file.path(output, "fig-effect-stability.pdf"), effect_plot, width = 11, height = 6.5,
       device = grDevices::cairo_pdf)

cost <- subset(runtime, stage == "model")
cost$metric <- "Optimisation time (seconds)"
cost$value <- cost$fitting_seconds
cost$converged <- convergence$converged[match(
  with(cost, paste(order, budget, replicate)),
  with(convergence, paste(order, budget, replicate)))]
cost_plot <- curves_plot(cost, "Optimisation time (seconds)",
  "Time for the model optimiser. Sampling, design construction and scoring are reported separately.") +
  scale_y_log10()
ggsave(file.path(output, "fig-computational-cost.pdf"), cost_plot, width = 11, height = 4,
       device = grDevices::cairo_pdf)

predictor_labels <- c(TP = "Phosphorus", TN = "Nitrogen", pH = "pH",
  conductivity = "Conductivity", DOC = "Organic carbon", lake_area = "Lake area",
  air_temperature = "Temperature", agriculture = "Agriculture",
  "Geographic distance" = "Geographic distance")
units <- c(TP = "log₁₀ µg/L", TN = "log₁₀ µg/L", pH = "standard pH units",
  conductivity = "log₁₀ µS/cm", DOC = "log1p mg/L", lake_area = "log₁₀ ha",
  air_temperature = "°C", agriculture = "log1p %", "Geographic distance" = "km")
plot_effects <- function(k) {
  grid <- subset(budget_grid, order == k & multiplier %in% c("0.50", "1.00", "2.00") &
                   is.finite(budget))
  starting_only <- !nrow(grid)
  if (starting_only) grid <- subset(budget_grid, order == k & multiplier == "start")
  entries <- Filter(function(x) x$order == k && x$budget %in% grid$budget, usable)
  if (!length(entries)) {
    return(ggplot() +
      annotate("text", x = 0, y = 0, label = if (is.na(plan_table$estimated_uniform_sets[plan_table$order == k])) {
        "No coverage estimate was available. There are no M-based comparisons at this order."
      } else "No converged fits were available at the requested coverage-based budgets.") +
      labs(title = paste("Order", k)) + theme_void())
  }
  levels <- unique(grid$budget)
  budget_labels <- vapply(levels, function(m) {
    label <- if (starting_only) {
      "Starting budget"
    } else if (any(grid$exact[grid$budget == m])) {
      "All pairs"
    } else paste0(paste(grid$multiplier[grid$budget == m], collapse = " / "), " M")
    paste0(label, " (", format(m, big.mark = ",", scientific = FALSE), " draws)")
  }, character(1))
  effect <- function(table) {
    bind_rows(lapply(entries, function(x) {
      cbind(x$effects[[table]], group = factor(x$budget, levels = levels, labels = budget_labels),
            replicate = x$replicate)
    }))
  }
  p <- effect("position")
  p$predictor <- factor(p$predictor, levels = rev(names(predictor_labels)[1:8]))
  p$slot <- as.integer(p$predictor) - .35 +
    .7 * (as.integer(p$group) - .5) / length(levels)
  pp <- ggplot(p, aes(estimate, slot, colour = group)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    stat_summary(fun.min = min, fun.max = max, fun = median, geom = "pointrange",
                 orientation = "y", linewidth = .5, show.legend = FALSE) +
    scale_y_continuous(breaks = seq_len(8), labels = rev(predictor_labels[1:8])) +
    labs(x = "Position coefficient", y = NULL, title = "Environmental position", colour = NULL) +
    scale_colour_manual(values = unname(colours), drop = FALSE)
  s <- effect("spread")
  rows <- lapply(names(predictor_labels), function(pred) {
    d <- subset(s, predictor == pred)
    ribbon <- aggregate(transformation ~ gradient + group, d, function(x) c(min(x), median(x), max(x)))
    summary <- data.frame(ribbon[c("gradient", "group")], lower = ribbon$transformation[, 1L],
                          mid = ribbon$transformation[, 2L], upper = ribbon$transformation[, 3L])
    ggplot(summary, aes(gradient, mid, colour = group, fill = group)) +
      geom_ribbon(aes(ymin = lower, ymax = upper), colour = NA, alpha = .14, show.legend = FALSE) +
      geom_line(linewidth = .8) +
      labs(x = units[[pred]],
           y = if (match(pred, names(predictor_labels)) %% 3L == 1L) "Transformation (logit scale)",
           title = predictor_labels[[pred]], colour = NULL) +
      scale_colour_manual(values = unname(colours), drop = FALSE) +
      scale_fill_manual(values = unname(colours), guide = "none", drop = FALSE)
  })
  pp / wrap_plots(rows, ncol = 3) +
    plot_layout(heights = c(1.05, 2.4), guides = "collect") +
    plot_annotation(title = paste("Order", k, "environmental relationships"),
      subtitle = paste(
        if (starting_only) "Coverage estimate unavailable. Starting fits only." else "",
        "Points and lines are medians. Intervals and ribbons show numerical sampling ranges."
      ))
}
grDevices::cairo_pdf(file.path(output, "fig-environmental-effects.pdf"), width = 11, height = 11)
for (k in orders) print(plot_effects(k))
invisible(grDevices::dev.off())
