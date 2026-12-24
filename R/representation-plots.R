.status_colours <- c(representative = "#438B79", exact = "#226B8A", resource_limit = "#B44C43",
  memory_infeasible = "#B44C43", precision_not_reached = "#D5AC64", benchmark_mismatch = "#B7789B",
  unresolved_information = "#D5AC64", negligible_variation = "grey65", no_variation = "grey40")
.status_labels <- c(representative = "Representative", exact = "All combinations",
  resource_limit = "Over combination limit", memory_infeasible = "Over memory",
  precision_not_reached = "Criteria not met", benchmark_mismatch = "Benchmark mismatch",
  unresolved_information = "Information unresolved", negligible_variation = "Negligible variation",
  no_variation = "No variation")
.method_colours <- c(uniform = "#32788E", species = "#438B79", environmental = "#B7789B", exact = "#525252")
.method_labels <- c(uniform = "Uniform", species = "Species-informed",
                    environmental = "Environmental", exact = "All combinations")

.status_scale <- function() ggplot2::scale_colour_manual(values = .status_colours, labels = .status_labels,
                                                         name = NULL)
.order_scale <- function(orders) {
  if (max(orders) > 40) ggplot2::scale_x_log10() else
    ggplot2::scale_x_continuous(breaks = function(l) unique(round(pretty(l))))
}

.plot_plan_sharing <- function(plan) {
  d <- plan$table[is.finite(plan$table$sharing_probability), , drop = FALSE]
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$order, .data$sharing_probability)) +
    ggplot2::geom_hline(yintercept = plan$settings$min_sharing, linetype = "dashed", colour = "grey55") +
    ggplot2::geom_line(colour = "grey60", linewidth = .6) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$modelling), size = 2) +
    ggplot2::scale_colour_manual(values = c(`TRUE` = "#226866", `FALSE` = "grey65"),
      labels = c(`TRUE` = "Worth modelling", `FALSE` = "Not recommended"), name = NULL) +
    .order_scale(plan$table$order) + ggplot2::scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1)) +
    ggplot2::labs(x = "Zeta order", y = "Combinations sharing a species", title = "Orders worth modelling") +
    .multisite_theme()
  if (is.na(plan$max_model_order)) p else
    p + ggplot2::geom_vline(xintercept = plan$max_model_order, linetype = "dotted", colour = "#226866")
}

.plot_plan_budget <- function(plan) {
  d <- plan$table[is.finite(plan$table$required_sets), , drop = FALSE]
  if (!nrow(d)) stop("No order has a sampling budget.", call. = FALSE)
  ggplot2::ggplot(d, ggplot2::aes(.data$order, .data$required_sets)) +
    ggplot2::geom_line(colour = "grey60", linewidth = .6) +
    ggplot2::geom_point(ggplot2::aes(colour = .data$method, shape = .data$feasible), size = 2.4) +
    ggplot2::scale_colour_manual(values = .method_colours, labels = .method_labels, name = NULL,
                                 na.value = "#B44C43", na.translate = FALSE) +
    ggplot2::scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 4),
                                labels = c(`TRUE` = "Usable", `FALSE` = "Not usable"), name = NULL,
                                guide = if (all(d$feasible)) "none" else "legend") +
    .order_scale(d$order) + ggplot2::scale_y_log10(labels = scales::label_comma()) +
    ggplot2::labs(x = "Zeta order", y = "Combinations", title = "Combinations for models") + .multisite_theme()
}

.plot_plan_efficiency <- function(plan) {
  d <- plan$methods
  d <- if (!is.null(d)) d[is.finite(d$forecast_sets), , drop = FALSE]
  if (is.null(d) || !nrow(d)) return(NULL)
  ggplot2::ggplot(d, ggplot2::aes(.data$order, .data$forecast_sets, colour = .data$method)) +
    ggplot2::geom_line(linewidth = .8) + ggplot2::geom_point(size = 1.6) +
    ggplot2::scale_colour_manual(values = .method_colours, labels = .method_labels, name = NULL) +
    .order_scale(d$order) + ggplot2::scale_y_log10(labels = scales::label_comma()) +
    ggplot2::labs(x = "Zeta order", y = "Forecast combinations", title = "Method efficiency") +
    .multisite_theme()
}

.plot_plan_representation <- function(plan) {
  d <- plan$table
  s <- plan$settings
  long <- rbind(
    data.frame(order = d$order, value = d$composition_error / s$tolerance, criterion = "Composition"),
    data.frame(order = d$order, value = d$environment_error / s$tolerance, criterion = "Environment"),
    data.frame(order = d$order, value = d$joint_error / s$tolerance, criterion = "Joint"),
    data.frame(order = d$order, value = d$distribution_bound / s$distribution_tolerance, criterion = "Distribution"))
  long <- long[is.finite(long$value), , drop = FALSE]
  if (!nrow(long)) return(NULL)
  ggplot2::ggplot(long, ggplot2::aes(.data$order, .data$value, colour = .data$criterion)) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", colour = "grey55") +
    ggplot2::geom_line(linewidth = .8) + ggplot2::geom_point(size = 1.6) +
    ggplot2::scale_colour_manual(values = c(Composition = "#226B8A", Environment = "#B7789B",
      Joint = "#D5AC64", Distribution = "#525252"), name = NULL) + .order_scale(long$order) +
    ggplot2::expand_limits(y = 0) +
    ggplot2::labs(x = "Zeta order", y = "Error bound / limit", title = "Representation") + .multisite_theme()
}

.plot_sampling_plan <- function(plan) {
  panels <- list(.plot_plan_sharing(plan),
                 if (any(is.finite(plan$table$required_sets))) .plot_plan_budget(plan),
                 .plot_plan_efficiency(plan), .plot_plan_representation(plan))
  panels <- lapply(panels[!vapply(panels, is.null, logical(1L))], function(p) {
    p + ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2L, byrow = TRUE))
  })
  patchwork::wrap_plots(panels, ncol = 2) +
    patchwork::plot_annotation(tag_levels = "A")
}

# Combination budgets, the matrix index limit and order status. Triangles mark
# orders without a budget.
.plot_order_feasibility <- function(x) {
  plan <- .zeta_plan(x)
  d <- plan$table
  d$resolved <- is.finite(d$required_sets)
  d$shown <- ifelse(d$resolved, d$required_sets, min(c(d$index_limit, d$required_sets[d$resolved])) / 10)
  ggplot2::ggplot(d, ggplot2::aes(x = .data$order)) +
    ggplot2::geom_line(ggplot2::aes(y = .data$index_limit, linetype = "Matrix index limit"), colour = "grey40") +
    ggplot2::geom_line(ggplot2::aes(y = pmin(.data$possible, 1e12), linetype = "Possible combinations"), colour = "grey70") +
    ggplot2::geom_point(ggplot2::aes(y = .data$shown, colour = .data$status, shape = .data$resolved), size = 2.6) +
    .status_scale() +
    ggplot2::scale_linetype_manual(values = c(`Matrix index limit` = "solid", `Possible combinations` = "dotted"), name = NULL) +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 17, `TRUE` = 16), name = NULL,
                                labels = c(`FALSE` = "No budget", `TRUE` = "Budget")) +
    .order_scale(d$order) + ggplot2::scale_y_log10(labels = scales::label_log()) +
    ggplot2::labs(x = "Zeta order", y = "Combinations") + .multisite_theme() +
    ggplot2::theme(legend.box = "vertical", legend.spacing.y = ggplot2::unit(0, "pt"))
}
