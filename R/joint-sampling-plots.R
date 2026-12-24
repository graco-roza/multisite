#' Summarise and plot joint representation diagnostics
#'
#' @rdname multisite-joint-sampling-plots
#' @keywords internal
#' @param object,x A community-aware result from [msgdum_sampling()].
#' @param type Plot complete-support accumulation checkpoints or the budget
#'   and its empirical interval for each strategy.
#' @param ... Additional arguments, currently unused.
#' @return `summary()` returns the order-by-strategy table. `plot()` returns
#'   an editable ggplot. `print()` returns the object invisibly.
#' @export
summary.multisite_joint_sampling <- function(object, ...) {
  object$summary
}

#' @rdname multisite-joint-sampling-plots
#' @export
print.multisite_joint_sampling <- function(x, ...) {
  cat("Joint response and environmental sampling\n")
  print(x$summary[c("order", "strategy", "recommended_sets", "passing_fraction",
                    "audit_passed", "termination", "best_verified")], row.names = FALSE)
  invisible(x)
}

#' @rdname multisite-joint-sampling-plots
#' @export
plot.multisite_joint_sampling <- function(x, type = c("coverage", "budget"), ...) {
  type <- match.arg(type)
  colours <- c(uniform = "#32788E", species = "#438B79", environmental = "#B7789B",
               exact = "#525252")
  theme <- ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(legend.position = "bottom", strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold"))
  x_scale <- ggplot2::scale_x_log10(labels = scales::label_number(big.mark = ","))
  strategy_scale <- ggplot2::scale_colour_manual(values = colours)
  if (type == "budget") {
    d <- x$summary
    accepted <- d[is.finite(d$recommended_sets), ]
    missing <- d[!is.finite(d$recommended_sets), ]
    missing$anchor <- rep(min(x$settings$min_sets), nrow(missing))
    missing$label <- gsub("_", " ", missing$termination, fixed = TRUE)
    return(ggplot2::ggplot(d, ggplot2::aes(y = .data$strategy, colour = .data$strategy)) +
      ggplot2::geom_segment(
        data = accepted[is.finite(accepted$lower_sets), ],
        ggplot2::aes(x = .data$lower_sets, xend = .data$upper_sets, yend = .data$strategy)) +
      ggplot2::geom_point(data = accepted, ggplot2::aes(x = .data$recommended_sets,
                                                       shape = .data$audit_passed), size = 2.5) +
      ggplot2::geom_text(data = missing, ggplot2::aes(x = .data$anchor, label = .data$label),
                         hjust = 0, size = 3, show.legend = FALSE) +
      ggplot2::facet_wrap(ggplot2::vars(.data$order), scales = "free_x") + x_scale +
      strategy_scale + ggplot2::scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1),
                                                     labels = c("Failed", "Passed")) +
      ggplot2::scale_y_discrete(drop = FALSE) +
      ggplot2::labs(x = "Estimated combinations", y = NULL, shape = "Independent audit",
                   colour = NULL, caption = "Text marks strategies without a recommended budget.") +
      theme)
  }
  metrics <- c(environmental_coverage = "Environmental coverage",
               response_coverage = "Response coverage", joint_coverage = "Joint coverage",
               projected_distance = "Joint distribution discrepancy")
  long <- function(input) {
    do.call(rbind, lapply(names(metrics), function(metric) {
      data.frame(order = input$order, strategy = input$strategy, budget = input$budget,
                 metric = factor(rep(metrics[[metric]], nrow(input)), levels = unname(metrics)),
                 value = input[[metric]])
    }))
  }
  d <- long(x$history)
  audit <- long(x$audit)
  groups <- split(d, interaction(d$order, d$strategy, d$budget, d$metric, drop = TRUE))
  complete <- Filter(function(rows) nrow(rows) == x$settings$repeats, groups)
  alpha <- (1 - x$settings$interval) / 2
  curves <- do.call(rbind, lapply(complete, function(rows) {
    interval <- stats::quantile(rows$value, c(alpha, 1 - alpha), names = FALSE)
    cbind(rows[1L, c("order", "strategy", "budget", "metric")],
          mean = mean(rows$value), lower = interval[1L], upper = interval[2L],
          repetitions = nrow(rows))
  }))
  if (is.null(curves)) {
    curves <- cbind(d[FALSE, ], mean = numeric(), lower = numeric(),
                    upper = numeric(), repetitions = integer())
  }
  targets <- expand.grid(metric = factor(unname(metrics), levels = unname(metrics)),
                         order = x$settings$order)
  targets$target <- rep(c(x$settings$coverage, x$settings$response_coverage,
                          x$settings$joint_coverage, x$settings$distribution_tolerance),
                        length(x$settings$order))
  ggplot2::ggplot(curves, ggplot2::aes(x = .data$budget, y = .data$mean,
                                      colour = .data$strategy, fill = .data$strategy)) +
    ggplot2::geom_hline(data = targets, ggplot2::aes(yintercept = .data$target),
                        linetype = "dashed", colour = "grey45") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                         alpha = .12, colour = NA) +
    ggplot2::geom_line(data = curves[duplicated(curves[c("order", "strategy", "metric")]) |
      duplicated(curves[c("order", "strategy", "metric")], fromLast = TRUE), ], linewidth = .9) +
    ggplot2::geom_point(size = 1.5) +
    ggplot2::geom_point(data = audit, ggplot2::aes(y = .data$value), shape = 1, size = 3) +
    ggplot2::facet_grid(metric ~ order, scales = "free_y") + x_scale + strategy_scale +
    ggplot2::scale_fill_manual(values = colours) +
    ggplot2::labs(x = "Sampled combinations", y = NULL, colour = NULL, fill = NULL,
      caption = paste0("Each plotted checkpoint has ", x$settings$repeats,
        " repetitions per strategy. Open points show independent audits.")) + theme
}
