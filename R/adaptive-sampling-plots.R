#' Summarise and plot adaptive sampling diagnostics
#'
#' The default plot shows reference coverage, site representation and the
#' 95th-percentile RMS reference distance over the growing budget. Points
#' mark the selected budget. The space plot projects the sample and audit
#' to one predictor, so it displays a slice of the joint diagnostic.
#' With repeated sampling, the default plot shows audit coverage, minimum
#' site participation and the 95th-percentile RMS audit distance. Lines are
#' Monte Carlo means, ribbons are empirical intervals across repetitions
#' conditional on the common audit, and points mark median selected budgets.
#' The summary includes realised budget intervals and cap and audit-failure
#' rates when repetitions are available.
#' @param object A result from [msgdum_sampling()].
#' @param x A result from [msgdum_sampling()], or its summary for printing.
#' @param type Plot budget history (`"coverage"`), environmental position and
#'   spread (`"space"`) or pilot and fresh site counts (`"participation"`).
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
plot.multisite_sampling <- function(x, type = c("coverage", "space", "participation"), ...,
                                    predictor = NULL, max_points = 3000L) {
  type <- match.arg(type)
  if (type == "coverage") {
    if (!is.null(x$uncertainty)) return(.plot_sampling_uncertainty(x))
    h <- do.call(rbind, unname(lapply(x$results, "[[", "history")))
    metrics <- c("Environmental coverage" = "coverage",
                 "Site representation" = "site_coverage",
                 "95th percentile RMS distance" = "q95_distance")
    d <- do.call(rbind, lapply(seq_along(metrics), function(i) {
      data.frame(order = factor(h$order), n_sets = h$n_sets,
                 metric = factor(names(metrics)[i], levels = names(metrics)),
                 value = h[[metrics[i]]])
    }))
    targets <- data.frame(metric = factor(names(metrics), levels = names(metrics)),
                          value = c(x$target, x$site_target, x$tolerance))
    selected <- d[!duplicated(d[c("order", "metric")], fromLast = TRUE), , drop = FALSE]
    growing <- d[d$order %in% names(which(table(h$order) > 1L)), , drop = FALSE]
    return(ggplot2::ggplot(d, ggplot2::aes(.data$n_sets, .data$value, colour = .data$order)) +
      ggplot2::geom_hline(data = targets, ggplot2::aes(yintercept = .data$value),
                         colour = "grey55", linetype = "dashed") +
      ggplot2::geom_line(data = growing, ggplot2::aes(group = .data$order), linewidth = .65) +
      ggplot2::geom_point(data = selected, size = 2.4) +
      ggplot2::scale_x_log10() +
      ggplot2::facet_wrap(~metric, ncol = 1, scales = "free_y") +
      ggplot2::labs(x = "Number of combinations (log scale)", y = NULL, colour = "Zeta order") +
      .multisite_theme())
  }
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

.plot_sampling_uncertainty <- function(x) {
  metrics <- c(coverage = "Environmental coverage", min_participation = "Minimum site participation",
               q95_distance = "95th percentile RMS distance")
  u <- x$uncertainty
  d <- u$summary[u$summary$metric %in% names(metrics), , drop = FALSE]
  d$metric <- factor(d$metric, levels = names(metrics), labels = metrics)
  d$order <- factor(d$order, levels = sort(unique(d$order)))
  targets <- data.frame(metric = factor(metrics[c(1L, 3L)], levels = metrics),
                        value = c(x$target, x$tolerance))
  curves <- split(d, list(d$order, d$metric), drop = TRUE)
  markers <- do.call(rbind, lapply(curves, function(group) {
    k <- group$order[1L]
    budget <- u$selection_summary$median_budget[
      match(k, u$selection_summary$order)]
    y <- if (nrow(group) == 1L) group$mean[1L] else
      stats::approx(log(group$n_sets), group$mean, xout = log(budget), rule = 2)$y
    data.frame(order = k, metric = group$metric[1L], n_sets = budget, mean = y)
  }))
  growing <- d[d$order %in% names(which(table(d$order) > length(metrics))), , drop = FALSE]
  palette <- grDevices::colorRampPalette(c("#173F5F", "#32788E", "#65A88C", "#D5AC64"))(
    nlevels(d$order))

  # Each facet has its own y scale. Assign percent labels only to coverage.
  facet <- ggplot2::ggproto(NULL, ggplot2::facet_wrap(~metric, ncol = 1, scales = "free_y"),
    init_scales = function(self, layout, x_scale = NULL, y_scale = NULL, params) {
      scales <- ggplot2::ggproto_parent(ggplot2::FacetWrap, self)$init_scales(
        layout, x_scale, y_scale, params)
      if (!is.null(scales$y)) {
        for (i in unique(layout$SCALE_Y[layout$metric == metrics[1L]])) {
          scales$y[[i]]$labels <- scales::label_percent()
        }
      }
      scales
    })

  ggplot2::ggplot(d, ggplot2::aes(.data$n_sets, .data$mean, colour = .data$order, fill = .data$order)) +
    ggplot2::geom_hline(data = targets, ggplot2::aes(yintercept = .data$value),
                       linetype = "dashed", colour = "grey55", linewidth = .5) +
    ggplot2::geom_ribbon(data = growing, ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                        alpha = .18, colour = NA) +
    ggplot2::geom_line(data = growing, linewidth = .85) +
    ggplot2::geom_point(data = markers, size = 2.7) +
    facet +
    ggplot2::scale_x_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
    ggplot2::scale_colour_manual(values = palette) +
    ggplot2::scale_fill_manual(values = palette) +
    ggplot2::labs(x = "Number of combinations (log scale)", y = NULL,
                  colour = "Zeta order", fill = "Zeta order",
                  caption = paste0("Lines: Monte Carlo means. Ribbons: central ",
                    scales::percent(u$interval), " empirical intervals.\n",
                    "Points: median selected budgets.")) +
    .multisite_theme() +
    ggplot2::theme(strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold", hjust = 0))
}
