#' Summarise and plot adaptive sampling diagnostics
#'
#' The default figure shows environmental coverage accumulation, selected
#' versus possible budgets, and conditioning of the final sample. Repeated
#' runs show mean coverage and empirical intervals across repetitions.
#' The final independent audit is marked separately. The diagnostics view
#' shows coverage, minimum site participation and nearest-neighbour distance.
#' @param object A result from [msgdum_sampling()].
#' @param x A result from [msgdum_sampling()], or its summary for printing.
#' @param type Plot the sampling overview (`"overview"`), coverage accumulation
#'   (`"coverage"`), detailed accumulation
#'   diagnostics (`"diagnostics"`), environmental position and spread
#'   (`"space"`), or site counts (`"participation"`).
#' @param predictor Name of the predictor to display in the space plot.
#'   Defaults to the first variable predictor.
#' @param max_points Maximum number of plotted groups per source and order in
#'   the space plot. The display limit does not affect coverage calculations.
#' @param ... Additional print arguments.
#' @return A summary data frame or editable ggplot object.
#' @name multisite-sampling-diagnostics
NULL

#' @rdname multisite-sampling-diagnostics
#' @export
summary.multisite_sampling <- function(object, ...) {
  rows <- lapply(object$results, function(z) {
    reg <- z$regression$fresh
    data.frame(order = z$order, combinations = z$n_sets, possible = z$total_combinations,
      coverage = z$coverage, audit_coverage = z$audit_coverage,
      fresh_audit = unname(z$fresh_audit["coverage"]),
      site_coverage = z$site_coverage, design_rank = if (is.null(reg$rank)) NA else reg$rank,
      design_columns = if (is.null(reg$columns)) NA else reg$columns,
      design_condition = if (is.null(reg$condition)) NA else reg$condition,
      converged = z$converged, exact = z$exact, termination = z$termination)
  })
  out <- do.call(rbind, unname(rows))
  if (!is.null(object$uncertainty)) {
    selection <- object$uncertainty$selection_summary
    pick <- match(out$order, selection$order)
    out <- cbind(out, selection[pick, setdiff(names(selection), "order"), drop = FALSE])
  }
  structure(out, class = c("summary.multisite_sampling", "data.frame"), strategy = object$strategy)
}

#' @rdname multisite-sampling-diagnostics
#' @export
print.summary.multisite_sampling <- function(x, ...) {
  cat("Environmental coverage sampling (", attr(x, "strategy"), ")\n", sep = "")
  print(as.data.frame(x), row.names = FALSE, ...)
  invisible(x)
}

#' @rdname multisite-sampling-diagnostics
#' @export
print.multisite_sampling <- function(x, ...) {
  print(summary(x), ...)
  invisible(x)
}

#' @rdname multisite-sampling-diagnostics
#' @export
plot.multisite_sampling <- function(x, type = c("overview", "coverage", "space", "participation", "diagnostics"), ...,
                                    predictor = NULL, max_points = 3000L) {
  type <- match.arg(type)
  if (type == "overview") return(.plot_sampling_design(x))
  if (type == "coverage") return(.plot_sampling_coverage(x))
  if (type == "diagnostics") return(.plot_sampling_diagnostics(x))
  palette <- c(Pilot = "#226866", "Fresh uniform" = "#AE7336", Audit = "#92999E")
  if (type == "participation") {
    d <- do.call(rbind, lapply(x$results, function(z) {
      data.frame(order = z$order, site = seq_along(z$participation),
                 count = c(z$participation, z$fresh_participation),
                 source = rep(c("Pilot", "Fresh uniform"), each = length(z$participation)))
    }))
    return(ggplot2::ggplot(d, ggplot2::aes(.data$site, .data$count, colour = .data$source)) +
      ggplot2::geom_point(alpha = .55, size = 1.15) +
      ggplot2::facet_wrap(~order, labeller = ggplot2::label_both, scales = "free_y") +
      ggplot2::scale_colour_manual(values = palette) +
      ggplot2::labs(x = "Site index", y = "Combinations containing site", colour = NULL) +
      .multisite_theme())
  }
  predictors <- colnames(x$environmental_scaling$environment)
  if (is.null(predictor)) predictor <- predictors[1L]
  if (length(predictor) != 1L || !predictor %in% predictors) {
    stop("Choose a variable environmental predictor from the sampling design.", call. = FALSE)
  }
  max_points <- .set_design_integer(max_points, "max_points")
  select <- function(mat, k, source) {
    if (is.null(mat)) return(NULL)
    take <- unique(round(seq(1, nrow(mat), length.out = min(nrow(mat), max_points))))
    data.frame(order = k, position = mat[take, paste0(predictor, "_position")],
               spread = mat[take, paste0(predictor, "_spread")], source = source)
  }
  d <- do.call(rbind, lapply(x$results, function(z) rbind(
    select(z$audit_space, z$order, "Audit"), select(z$space, z$order, "Pilot"))))
  ggplot2::ggplot(d, ggplot2::aes(.data$position, .data$spread, colour = .data$source)) +
    ggplot2::geom_point(alpha = .47, size = 1.1) +
    ggplot2::facet_wrap(~order, labeller = ggplot2::label_both) +
    ggplot2::scale_colour_manual(values = palette) +
    ggplot2::labs(x = paste(predictor, "position (standardised)"),
                  y = paste(predictor, "spread (standardised)"), colour = NULL) +
    .multisite_theme()
}

.sampling_plot_data <- function(x) {
  if (!is.null(x$uncertainty)) return(x$uncertainty$summary)
  h <- do.call(rbind, unname(lapply(x$results, "[[", "history")))
  do.call(rbind, lapply(c("coverage", "min_participation", "q95_distance"), function(metric) {
    data.frame(order = h$order, n_sets = h$n_sets, metric = metric,
               mean = h[[metric]], lower = h[[metric]], upper = h[[metric]])
  }))
}

.sampling_palette <- function(orders) {
  stats::setNames(grDevices::colorRampPalette(c("#173F5F", "#32788E", "#65A88C", "#D5AC64"))(
    length(orders)), orders)
}

.sampling_curve <- function(d, palette, interval = NULL) {
  growing <- d[d$order %in% names(which(table(d$order) > 1L)), , drop = FALSE]
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$n_sets, .data$mean, colour = .data$order, fill = .data$order))
  if (!is.null(interval)) {
    p <- p + ggplot2::geom_ribbon(data = growing,
      ggplot2::aes(ymin = .data$lower, ymax = .data$upper), alpha = .20, colour = NA)
  }
  p + ggplot2::geom_line(data = growing, linewidth = .8) +
    ggplot2::geom_point(size = 1.65) +
    ggplot2::scale_x_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
    ggplot2::scale_colour_manual(values = palette) +
    ggplot2::scale_fill_manual(values = palette, guide = "none") +
    ggplot2::labs(x = "Sampled combinations (log scale)", colour = "Zeta order") +
    .multisite_theme()
}

.plot_sampling_coverage <- function(x) {
  h <- .sampling_plot_data(x)
  h <- h[h$metric == "coverage", , drop = FALSE]
  orders <- x$orders
  h$order <- factor(h$order, levels = orders)
  growing <- h[duplicated(h$order) | duplicated(h$order, fromLast = TRUE), , drop = FALSE]
  audit <- as.data.frame(summary(x))
  audit$order <- factor(audit$order, levels = orders)
  colours <- if (length(orders) <= 3L) {
    stats::setNames(c("#32788E", "#438B79", "#B7789B")[seq_along(orders)], orders)
  } else .sampling_palette(orders)
  p <- ggplot2::ggplot(h, ggplot2::aes(.data$n_sets, .data$mean, colour = .data$order, fill = .data$order))
  if (!is.null(x$uncertainty)) {
    p <- p + ggplot2::geom_ribbon(data = growing, ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                                  alpha = .16, colour = NA)
  }
  caption <- if (!is.null(x$uncertainty)) "Ribbons describe variation among sampling runs."
  p + ggplot2::geom_line(data = growing, linewidth = .9) +
    ggplot2::geom_point(size = 1.8) +
    ggplot2::geom_hline(yintercept = x$target, linetype = "dashed", colour = "grey45") +
    ggplot2::geom_point(data = audit,
      ggplot2::aes(.data$combinations, .data$fresh_audit, fill = .data$order),
      inherit.aes = FALSE, shape = 23, colour = "grey20", size = 3.3) +
    ggplot2::scale_x_log10(labels = scales::label_number(big.mark = ",")) +
    ggplot2::scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1)) +
    ggplot2::scale_colour_manual(values = colours) +
    ggplot2::scale_fill_manual(values = colours) +
    ggplot2::labs(x = "Sampled combinations", y = "Environmental coverage",
                  colour = "Zeta order", fill = "Zeta order",
                  caption = paste(c(caption, "Diamonds show independent coverage audits."), collapse = " "))
}

.plot_sampling_design <- function(x) {
  final <- as.data.frame(summary(x))
  orders <- sort(final$order)
  palette <- .sampling_palette(orders)
  final$order <- factor(final$order, levels = orders)
  h <- .sampling_plot_data(x)
  h <- h[h$metric == "coverage", , drop = FALSE]
  h$order <- factor(h$order, levels = orders)
  interval <- x$uncertainty$interval
  description <- if (is.null(interval)) "Single adaptive path." else
    paste0("Means and central ", scales::percent(interval), " empirical intervals across runs.")
  coverage <- .sampling_curve(h, palette, interval) +
    ggplot2::geom_hline(yintercept = x$target, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_point(data = final,
      ggplot2::aes(x = .data$combinations, y = .data$fresh_audit, fill = .data$order),
      inherit.aes = FALSE, shape = 23, size = 3, stroke = .45) +
    ggplot2::scale_y_continuous(labels = scales::label_percent()) +
    ggplot2::labs(title = "Environmental coverage", y = "Coverage",
      caption = paste(description, "Diamonds show the final independent audit.", sep = "\n"))
  count <- ggplot2::ggplot(final, ggplot2::aes(.data$order, colour = .data$order)) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = .data$combinations, ymax = .data$possible),
                            colour = "grey72", linewidth = .65) +
    ggplot2::geom_point(ggplot2::aes(y = .data$possible), shape = 1, colour = "grey40", size = 3) +
    ggplot2::geom_point(ggplot2::aes(y = .data$combinations), size = 2.4) +
    ggplot2::scale_y_log10(labels = scales::label_log()) +
    ggplot2::scale_colour_manual(values = palette, guide = "none") +
    ggplot2::labs(title = "Selected and possible combinations", x = "Zeta order",
      y = "Combinations (log scale)", caption = if (is.null(interval)) "Filled points show selected budgets." else
        "Filled points show selected budgets. Bars show empirical intervals.") +
    .multisite_theme()
  if (!is.null(interval)) {
    count <- count + ggplot2::geom_errorbar(
      ggplot2::aes(ymin = .data$lower_budget, ymax = .data$upper_budget), width = .20)
  }
  final$is_finite <- is.finite(final$design_condition) & final$design_condition > 0
  final$condition_label <- ifelse(final$is_finite,
    format(signif(final$design_condition, 3), trim = TRUE), "Unavailable")
  infinite <- is.infinite(final$design_condition)
  final$condition_label[infinite] <- "Infinite"
  deficient <- !is.na(final$design_rank) & final$design_rank < final$design_columns
  final$condition_label[deficient] <- paste0(final$condition_label[deficient], "\nRank ",
    final$design_rank[deficient], "/", final$design_columns[deficient])
  finite <- final[final$is_finite, , drop = FALSE]
  missing <- final[!final$is_finite, , drop = FALSE]
  conditioning <- ggplot2::ggplot(final, ggplot2::aes(.data$order, colour = .data$order)) +
    ggplot2::geom_point(data = finite, ggplot2::aes(y = .data$design_condition), size = 2.6) +
    ggplot2::geom_text(data = missing, ggplot2::aes(y = Inf, label = .data$condition_label),
      vjust = 1.4, size = 3, colour = "grey30") +
    ggplot2::scale_colour_manual(values = palette, guide = "none") +
    ggplot2::scale_x_discrete(drop = FALSE, limits = as.character(orders)) +
    ggplot2::scale_y_log10(expand = ggplot2::expansion(mult = c(.08, .27))) +
    ggplot2::labs(title = "Numerical conditioning", x = "Zeta order",
      y = "Condition number",
      caption = "Log scale. Nonfinite conditions are labelled.") +
    .multisite_theme()
  patchwork::wrap_plots(A = coverage, B = count, C = conditioning,
    design = "AA\nBC", heights = c(1.35, 1)) + patchwork::plot_annotation(tag_levels = "A")
}

.plot_sampling_diagnostics <- function(x) {
  h <- .sampling_plot_data(x)
  orders <- sort(x$orders)
  palette <- .sampling_palette(orders)
  h$order <- factor(h$order, levels = orders)
  metrics <- c(coverage = "Environmental coverage", min_participation = "Minimum site participation",
               q95_distance = "95th percentile RMS distance")
  panels <- lapply(names(metrics), function(metric) {
    p <- .sampling_curve(h[h$metric == metric, , drop = FALSE], palette, x$uncertainty$interval) +
      ggplot2::labs(y = metrics[[metric]])
    if (metric == "coverage") {
      p <- p + ggplot2::scale_y_continuous(labels = scales::label_percent()) +
        ggplot2::geom_hline(yintercept = x$target, linetype = "dashed", colour = "grey50")
    }
    if (metric == "q95_distance") {
      p <- p + ggplot2::geom_hline(yintercept = x$tolerance, linetype = "dashed", colour = "grey50")
    }
    p
  })
  patchwork::wrap_plots(panels, ncol = 1L, guides = "collect") &
    ggplot2::theme(legend.position = "bottom")
}
