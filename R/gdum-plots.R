#' Extract fitted GDUM position and spread effects
#'
#' Evaluate each environmental predictor's fitted I-spline transformation
#' using the training basis and its fitted spread coefficients. The mean
#' pairwise absolute difference in transformed values gives the predictor's
#' contribution to a group's logit dissimilarity.
#'
#' @param model An additive model fitted with [msgdum()] or
#'   [msgdum_components()], at one or several orders. For component models the
#'   effects describe total dissimilarity.
#' @param n_grid Number of evaluation points per predictor, including the
#'   fitted boundary knots (default 200).
#' @param uncertainty Optional result of [msgdum_bootstrap()] for this fit, used
#'   for the intervals of spread. Position intervals do not need it.
#' @param standardise Put the effects of different zeta orders on a comparable
#'   scale (default `FALSE`). See the section on comparing orders.
#' @param level Interval probability of position effects. By default the level of
#'   `uncertainty`, or 0.90 without it.
#' @return A list with `position`, `spread`, `magnitude` and `rug` data frames
#'   and a `linear` indicator. All frames identify the predictor and order.
#'   For linear position, `position` contains `estimate` per training
#'   standard deviation and `lower` and `upper` interval limits.
#'   For nonlinear position it gives `gradient` and `contribution` for the
#'   fitted site-level function. The `spread` frame gives `gradient` and
#'   `transformation` anchored at the lower fitted boundary. `magnitude`
#'   gives the sum of the I-spline coefficients, the maximum height of the
#'   spread curve. A model with geographic distance has a `Geographic distance`
#'   curve in `spread` and `magnitude`. The `rug`
#'   frame gives observed site values in `gradient`, and up to 200 mean
#'   distances of the fitted groups for geographic distance. With a bootstrap result,
#'   spread data include pointwise `lower` and `upper` limits, which are
#'   missing when fewer than 95% of the requested refits converge.
#' @section Uncertainty of position:
#'   Position intervals are calculated from the fitted model, without refitting.
#'   Combinations that share sites are not independent. The influence of each
#'   site on a coefficient is therefore obtained from the mean influence of the
#'   combinations that include it, and the variance of a coefficient from the
#'   variation of these influences among sites, with an addition for the
#'   sampling of combinations. The intervals use a t distribution with one degree
#'   of freedom less than the number of sites. They are approximate and can be too narrow with few
#'   sites at high orders.
#' @section Comparing zeta orders:
#'   Coefficients grow with the number of sites in a group, even when each site
#'   has the same effect at every order. With `standardise = TRUE`, position
#'   effects are multiplied by the mean dissimilarity of the fitted groups and
#'   divided by the order. They approximate the proportional loss of shared
#'   composition when one site of the group moves by one standard deviation.
#'   Spread effects are multiplied by the same mean and divided by the order
#'   minus one. The standardisation is approximate. Large changes between
#'   orders can be interpreted and small ones cannot. It is meant for orders
#'   of the same dataset.
#' @section Assumptions and limitations:
#'   Gradients are in the units supplied to the model. The curves describe
#'   individual fitted terms on the link scale. A site's nonlinear position
#'   contribution is averaged with those of the other sites in its group.
#'   Site-level ranges and rugs describe individual predictors. Joint
#'   environmental support among groups requires a separate diagnostic.
#' @references
#'   Hernández-Carrasco, D. et al. (2026). Accounting for the influence of
#'   community turnover along environmental gradients on compositional
#'   uniqueness. *Ecology Letters* 29, e70338. \doi{10.1111/ele.70338}.
#' @examples
#' sim <- simulate_metacommunity(35, 40, seed = 12)
#' model <- msgdum(sim$community, sim$environment, order = 3, n_sets = 250,
#'                 position = "linear", seed = 12)
#' msgdum_effects(model)$position
#' msgdum_effects(model, standardise = TRUE)$position
#' plot(model, type = "gdum")
#' @seealso [multisite-plots], [msgdum_position_design()]
#' @export
msgdum_effects <- function(model, n_grid = 200L, uncertainty = NULL, standardise = FALSE,
                           level = NULL) {
  if (inherits(model, "msgdum_orders")) {
    each <- lapply(unclass(model), msgdum_effects, n_grid = n_grid, uncertainty = uncertainty, standardise = standardise,
                   level = level)
    frames <- c("position", "spread", "magnitude", "rug")
    out <- lapply(stats::setNames(frames, frames), function(f) do.call(rbind, unname(lapply(each, "[[", f))))
    return(c(out, list(linear = each[[1L]]$linear)))
  }
  if (!.gdum_is_additive(model) && !.gdum_is_component(model)) {
    stop("Supply an additive model fitted with msgdum() or msgdum_components().", call. = FALSE)
  }
  n_grid <- .set_design_integer(n_grid, "n_grid", 2L)
  design <- model$training$design
  fit <- if (.gdum_is_component(model)) .component_total_engine(model) else model$engine
  basis <- design$basis
  predictors <- design$vars
  order <- design$order
  linear <- design$position == "linear"
  limits <- if (!is.null(uncertainty)) .gdum_effect_limits(model, uncertainty)
  if (is.null(level)) level <- if (is.null(uncertainty)) .9 else uncertainty$level
  .open_fraction(level, "level")
  covariance <- .position_covariance(model)$total$covariance
  reach <- stats::qt((1 + level) / 2, nrow(model$settings$community) - 1)
  add_position_limits <- function(d, value, B, columns) {
    half <- reach * sqrt(rowSums((B %*% covariance[columns, columns, drop = FALSE]) * B))
    d$lower <- d[[value]] - half
    d$upper <- d[[value]] + half
    d
  }
  add_limits <- function(d, B, columns) {
    if (!is.null(limits)) {
      interval <- limits(B, columns)
      d$lower <- interval[, 1L]
      d$upper <- interval[, 2L]
    }
    d
  }
  pieces <- lapply(seq_along(predictors), function(j) {
    p <- predictors[j]
    spline <- basis$splines[[j]]
    bounds <- attr(spline, "Boundary.knots")
    z <- seq(bounds[1L], bounds[2L], length.out = n_grid)
    gradient <- z * basis$scale[[p]] + basis$center[[p]]
    B <- stats::predict(spline, z)[, seq_len(3L), drop = FALSE]
    B <- sweep(B, 2L, B[1L, ], "-")
    spread_columns <- 1L + 3L * (j - 1L) + seq_len(3L)
    spread <- data.frame(predictor = p, order = order, gradient = gradient,
                         transformation = drop(B %*% fit$coef[spread_columns]))
    spread <- add_limits(spread, B, spread_columns)
    magnitude <- add_limits(data.frame(predictor = p, order = order,
      estimate = sum(fit$coef[spread_columns])), matrix(1, 1L, 3L), spread_columns)
    if (linear) {
      column <- 1L + fit$nd + j
      position <- data.frame(predictor = p, order = order,
        estimate = unname(fit$coef[column]))
      position <- add_position_limits(position, "estimate", matrix(1), j)
    } else {
      t <- (z - mean(bounds)) / (diff(bounds) / 2)
      columns <- 1L + fit$nd + 3L * (j - 1L) + seq_len(3L)
      P <- cbind(z, t^2, t^3)
      position <- data.frame(predictor = p, order = order, gradient = gradient,
                             contribution = drop(P %*% fit$coef[columns]))
      position <- add_position_limits(position, "contribution", P, columns - 1L - fit$nd)
    }
    rug <- data.frame(predictor = p, order = order, gradient = model$settings$environment[[p]])
    list(position = position, spread = spread, magnitude = magnitude, rug = rug)
  })
  if (if (.gdum_is_component(model)) !is.null(design$geo) else fit$has_distance) {
    z <- seq(0, 1, length.out = n_grid)
    B <- unclass(stats::predict(design$dist_basis, z))[, seq_len(3L), drop = FALSE]
    B <- sweep(B, 2L, B[1L, ], "-")
    columns <- 1L + 3L * length(predictors) + seq_len(3L)
    label <- "Geographic distance"
    curve <- data.frame(predictor = label, order = order,
      gradient = design$dist_range[1L] + z * diff(design$dist_range), transformation = drop(B %*% fit$coef[columns]))
    height <- data.frame(predictor = label, order = order, estimate = sum(fit$coef[columns]))
    # Evenly ranked mean distances of the fitted groups, including both ends.
    distance <- sort(meanpair_dist_cpp(unname(site_distances(as.matrix(model$settings$coordinates),
      model$settings$lonlat)), design$idx))
    distance <- distance[unique(round(seq(1, length(distance), length.out = min(200L, length(distance)))))]
    pieces <- c(pieces, list(list(rug = data.frame(predictor = label, order = order, gradient = distance),
                                  spread = add_limits(curve, B, columns),
                                  magnitude = add_limits(height, matrix(1, 1L, 3L), columns))))
  }
  result <- lapply(c("position", "spread", "magnitude", "rug"), function(name) {
    do.call(rbind, lapply(pieces, "[[", name))
  })
  names(result) <- c("position", "spread", "magnitude", "rug")
  if (standardise) {
    # d log(1 - D) = -D d logit(D), so this gives the change in shared composition.
    y <- model$training$response
    if (is.matrix(y)) y <- y[, 1L]
    rate <- stats::weighted.mean(as.numeric(y), model$training$weights)
    rescale <- function(d, by) {
      columns <- intersect(c("estimate", "contribution", "transformation", "lower", "upper"), names(d))
      d[columns] <- lapply(d[columns], `*`, by)
      d
    }
    result$position <- rescale(result$position, rate / order)
    result$spread <- rescale(result$spread, rate / (order - 1))
    result$magnitude <- rescale(result$magnitude, rate / (order - 1))
  }
  c(result, list(linear = linear))
}

# The GDM display: rising spread curves with a forest plot of position, one row
# per order. Without overlay, the orders share one panel per predictor.
.plot_msgdum_gdum <- function(models, position_intervals, gradient_units, uncertainty, predictor_labels,
                              overlay = NULL, standardise = FALSE) {
  if (standardise && !is.null(position_intervals)) {
    stop("Use uncertainty instead of position_intervals with standardise = TRUE.", call. = FALSE)
  }
  effects <- lapply(models, msgdum_effects, uncertainty = uncertainty, standardise = standardise)
  linear <- effects[[1L]]$linear
  curves <- unique(effects[[1L]]$spread$predictor)
  if (!all(vapply(effects, function(x) {
    identical(x$linear, linear) && identical(unique(x$spread$predictor), curves)
  }, logical(1)))) {
    stop("Compared models must use the same position form and predictors in the same order.", call. = FALSE)
  }
  orders <- vapply(effects, function(x) x$position$order[1L], integer(1L))
  if (anyDuplicated(orders)) stop("Compared models must have distinct orders.", call. = FALSE)
  bind <- function(name) {
    d <- do.call(rbind, unname(lapply(effects, "[[", name)))
    if (is.null(d$lower)) d$lower <- d$upper <- rep(NA_real_, nrow(d))
    d
  }
  position <- bind("position")
  spread <- bind("spread")
  magnitude <- bind("magnitude")
  rug <- bind("rug")[c("predictor", "order", "gradient")]
  if (!is.null(position_intervals)) {
    if (!linear) stop("Position coefficient intervals require linear position models.", call. = FALSE)
    position <- .gdum_position_intervals(position, position_intervals)
  }
  as_order <- function(k) factor(k, levels = orders)
  position$order <- as_order(position$order)
  spread$order <- as_order(spread$order)
  magnitude$order <- as_order(magnitude$order)
  rug$order <- as_order(rug$order)
  magnitude$label <- paste("Sum =", formatC(magnitude$estimate, format = "f", digits = 2L))
  labels <- stats::setNames(curves, curves)
  if ("Geographic distance" %in% curves && isTRUE(models[[1L]]$settings$lonlat)) {
    labels[["Geographic distance"]] <- "Geographic distance (km)"
  }
  known <- intersect(names(predictor_labels), curves)
  labels[known] <- predictor_labels[known]
  if (is.null(overlay)) overlay <- linear
  if (overlay) {
    if (!linear) stop("A forest plot needs linear position. Use overlay = FALSE.", call. = FALSE)
    return(.gdum_overlay_plot(position, spread, magnitude, rug, labels, standardise))
  }
  colours <- if (length(orders) == 1L) "#32788E" else
    grDevices::colorRampPalette(c("#6DB3A3", "#32788E", "#1B2F4B"))(length(orders))
  colours <- stats::setNames(colours, orders)
  theme <- ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
                   plot.subtitle = ggplot2::element_text(face = "bold", size = 10))
  scales <- list(ggplot2::scale_colour_manual(values = colours, name = "Zeta order"),
                 ggplot2::scale_fill_manual(values = colours, guide = "none"))
  legend <- length(orders) > 1L

  curve_grid <- function(data, value, predictors, y_label, tag, rising, legend) {
    n_col <- min(4L, length(predictors))
    panels <- lapply(seq_along(predictors), function(j) {
      p <- predictors[j]
      d <- data[data$predictor == p, , drop = FALSE]
      bands <- d[is.finite(d$lower) & is.finite(d$upper), , drop = FALSE]
      # One order shares a scale among predictors. High orders would hide the
      # low ones on a shared scale, so several orders use one per predictor.
      shown <- if (length(orders) == 1L) data else d
      limits <- range(0, shown[[value]], shown$lower, shown$upper, na.rm = TRUE)
      axis <- .gdum_axis_label(p, gradient_units, labels)
      ggplot2::ggplot(d, ggplot2::aes(.data$gradient, .data[[value]], colour = .data$order)) +
        (if (nrow(bands)) ggplot2::geom_ribbon(data = bands,
          ggplot2::aes(ymin = .data$lower, ymax = .data$upper, fill = .data$order), alpha = .14, colour = NA)) +
        ggplot2::geom_line(linewidth = .6, show.legend = legend) +
        .gdum_dots(.curve_dots(d, rug, value), "gradient", value, by = "order") +
        (if (rising) ggplot2::geom_text(data = magnitude[magnitude$predictor == p, , drop = FALSE],
          ggplot2::aes(x = -Inf, y = Inf, label = .data$label, vjust = 1.4 * as.integer(.data$order)),
          hjust = -.1, size = 3.2, show.legend = FALSE)) +
        ggplot2::scale_y_continuous(limits = limits, expand = ggplot2::expansion(mult = c(if (rising) 0 else .05, .08))) +
        scales +
        ggplot2::labs(x = axis, subtitle = if (axis != labels[[p]]) labels[[p]],
                      y = if ((j - 1L) %% n_col == 0L) y_label,
                      tag = if (j == 1L) tag) + theme
    })
    patchwork::wrap_plots(panels, ncol = n_col)
  }

  predictors <- unique(position$predictor)
  if (linear) {
    position$predictor <- factor(position$predictor, levels = rev(predictors))
    dodge <- ggplot2::position_dodge(width = .6)
    p_position <- ggplot2::ggplot(position, ggplot2::aes(.data$predictor, .data$estimate, colour = .data$order)) +
      ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55") +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
        position = dodge, width = .12, linewidth = .7, na.rm = TRUE, show.legend = FALSE) +
      ggplot2::geom_point(position = dodge, size = 2.4, show.legend = FALSE) +
      ggplot2::scale_x_discrete(labels = labels) + scales + ggplot2::coord_flip() +
      ggplot2::labs(x = NULL, y = if (standardise) "Standardised position effect" else
                      "Change in dissimilarity as the group average increases (logit per SD)",
                    tag = "A") + theme
  } else {
    p_position <- curve_grid(position, "contribution", predictors,
                             if (standardise) "Standardised effect of position" else "Effect of position",
                             "A", FALSE, FALSE)
  }
  p_spread <- curve_grid(spread, "transformation", curves,
                         if (standardise) "Standardised ecological distance" else "Partial ecological distance",
                         "B", TRUE, legend)
  rows <- function(k) ceiling(k / min(4L, k))
  heights <- c(if (linear) max(.8, .11 * length(predictors) * sqrt(length(orders))) else rows(length(predictors)),
               rows(length(curves)))
  patchwork::wrap_plots(p_position, p_spread, ncol = 1L, guides = "collect", heights = heights) &
    ggplot2::theme(legend.position = "bottom", plot.tag = ggplot2::element_text(face = "bold"))
}

# The height of each curve at the observed values, one dot per distinct value.
.curve_dots <- function(curves, rug, value) {
  pieces <- split(curves, list(curves$predictor, curves$order), drop = TRUE)
  out <- lapply(pieces, function(d) {
    x <- sort(unique(rug$gradient[rug$predictor == d$predictor[1L] & rug$order == d$order[1L]]))
    # Draw in a scattered order. In sorted order, each dot would cover the last
    # one and leave only its white outline where values are dense.
    x <- x[order((seq_along(x) * 0.618034) %% 1)]
    out <- d[rep(1L, length(x)), c("predictor", "order")]
    out$gradient <- x
    out[[value]] <- stats::approx(d$gradient, d[[value]], x, rule = 2)$y
    out
  })
  do.call(rbind, unname(out))
}

# White outlines keep neighbouring dots apart. `colour` gives one fixed fill.
.gdum_dots <- function(data, x, y, by = "predictor", colour = NULL) {
  dots <- function(...) ggplot2::geom_point(data = data, ..., shape = 21, colour = "white", size = 2.1,
                                            stroke = .3, show.legend = FALSE)
  if (is.null(colour)) dots(ggplot2::aes(.data[[x]], .data[[y]], fill = .data[[by]])) else
    dots(ggplot2::aes(.data[[x]], .data[[y]]), fill = colour)
}

# Move labels apart to a minimum gap, keeping their order.
.spread_labels <- function(y, gap) {
  o <- order(y)
  z <- y[o]
  for (i in seq_along(z)[-1L]) z[i] <- max(z[i], z[i - 1L] + gap)
  y[o] <- z
  y
}

# All predictors together, one row per order: spread curves on a common
# standardised axis, named at their ends, beside position in the same colours.
# Explanations are in the help page, because figures get a caption in the text.
.gdum_overlay_plot <- function(position, spread, magnitude, rug, labels, standardised = FALSE) {
  geographic <- "Geographic distance"
  orders <- levels(position$order)
  first <- magnitude[magnitude$order == orders[1L] & magnitude$predictor != geographic, , drop = FALSE]
  predictors <- first$predictor[order(-first$estimate)]
  palette <- c("#226B8A", "#9A4D24", "#58734D", "#75568B", "#B58B00", "#8A2D5B",
               "#2F9C8C", "#D0714B", "#4A5A9A", "#8C8C3A", "#6B4A3A", "#505050")
  colours <- stats::setNames(rep_len(palette, length(predictors)), predictors)
  first <- rug[rug$order == orders[1L], , drop = FALSE]
  sites <- split(first$gradient, first$predictor)
  standardise <- function(d) {
    d$z <- (d$gradient - vapply(sites, mean, 0)[d$predictor]) / vapply(sites, stats::sd, 0)[d$predictor]
    d
  }
  curves <- standardise(spread[spread$predictor != geographic, , drop = FALSE])
  dots <- .curve_dots(spread, rug, "transformation")
  near <- standardise(dots[dots$predictor != geographic, , drop = FALSE])
  far <- dots[dots$predictor == geographic, , drop = FALSE]
  position$predictor <- factor(position$predictor, rev(predictors))
  distance <- spread[spread$predictor == geographic, , drop = FALSE]
  rows <- lapply(orders, function(k) .gdum_overlay_row(
    curves[curves$order == k, , drop = FALSE], position[position$order == k, , drop = FALSE],
    distance[distance$order == k, , drop = FALSE], near[near$order == k, , drop = FALSE],
    far[far$order == k, , drop = FALSE], colours, labels,
    title = if (length(orders) > 1L) paste("Order", k), last = k == orders[length(orders)],
    limits = if (standardised) list(y = 1.05 * max(spread$transformation),
      x = range(0, position$estimate, position$lower, position$upper, na.rm = TRUE))))
  panels <- length(rows[[1L]])
  patchwork::wrap_plots(do.call(c, rows), ncol = panels, widths = c(1.6, 1, .8)[seq_len(panels)]) +
    patchwork::plot_annotation(tag_levels = "A") & ggplot2::theme(plot.tag = ggplot2::element_text(face = "bold"))
}

.gdum_overlay_row <- function(curves, position, distance, near, far, colours, labels, title, last, limits = NULL) {
  theme <- ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold", size = 12), legend.position = "none")
  top <- 1.05 * max(curves$transformation, distance$transformation, .Machine$double.eps)
  if (!is.null(limits)) top <- limits$y
  ends <- do.call(rbind, lapply(split(curves, curves$predictor), function(d) d[which.max(d$z), ]))
  width <- diff(range(curves$z))
  ends$at <- max(curves$z) + .05 * width
  ends$y <- .spread_labels(ends$transformation, .055 * top)
  ends$label <- labels[ends$predictor]
  room <- .024 * width * max(nchar(ends$label))
  y_scale <- ggplot2::scale_y_continuous(limits = c(0, max(top, ends$y)),
                                         expand = ggplot2::expansion(mult = c(.015, .02)))
  p_spread <- ggplot2::ggplot(curves, ggplot2::aes(.data$z, .data$transformation, colour = .data$predictor)) +
    ggplot2::geom_segment(data = ends, ggplot2::aes(xend = .data$at, yend = .data$y), linewidth = .25, alpha = .6) +
    ggplot2::geom_line(linewidth = .6) + .gdum_dots(near, "z", "transformation") +
    ggplot2::geom_text(data = ends, ggplot2::aes(x = .data$at + .01 * width, y = .data$y, label = .data$label),
                       hjust = 0, size = 3.3) +
    ggplot2::scale_colour_manual(values = colours) + ggplot2::scale_fill_manual(values = colours) + y_scale +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(.02, 0), add = c(0, room))) +
    ggplot2::labs(x = if (last) "Predictor value (standard deviations from the mean)",
                  y = if (is.null(limits)) "Partial ecological distance" else "Standardised ecological distance", title = title) + theme
  p_position <- ggplot2::ggplot(position, ggplot2::aes(.data$estimate, .data$predictor, colour = .data$predictor)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55") +
    ggplot2::geom_linerange(ggplot2::aes(xmin = .data$lower, xmax = .data$upper), linewidth = .9, na.rm = TRUE) +
    ggplot2::geom_point(size = 2.6) + ggplot2::scale_colour_manual(values = colours) +
    ggplot2::scale_y_discrete(labels = labels) +
    ggplot2::labs(x = if (last) (if (is.null(limits)) "Position effect (per standard deviation)" else
      "Standardised position effect"), y = NULL) + theme
  if (!is.null(limits)) p_position <- p_position + ggplot2::coord_cartesian(xlim = limits$x)
  if (!nrow(distance)) return(list(p_spread, p_position))
  p_distance <- ggplot2::ggplot(distance, ggplot2::aes(.data$gradient, .data$transformation)) +
    ggplot2::geom_line(linewidth = .6, colour = "grey40") +
    .gdum_dots(far, "gradient", "transformation", colour = "grey40") + y_scale +
    ggplot2::labs(x = if (last) labels[["Geographic distance"]], y = NULL) + theme
  list(p_spread, p_position, p_distance)
}

.gdum_position_intervals <- function(position, intervals) {
  if (!is.data.frame(intervals) ||
      !all(c("predictor", "order", "lower", "upper") %in% names(intervals)) ||
      !is.numeric(intervals$lower) || !is.numeric(intervals$upper) ||
      any(is.infinite(intervals$lower) | is.infinite(intervals$upper)) ||
      any(is.na(intervals$lower) != is.na(intervals$upper)) ||
      any(intervals$lower > intervals$upper, na.rm = TRUE)) {
    stop("Supply position intervals with predictor, order, lower and upper columns and valid limits.",
         call. = FALSE)
  }
  keys <- paste(intervals$order, intervals$predictor)
  model_keys <- paste(position$order, position$predictor)
  if (anyDuplicated(keys) || any(!keys %in% model_keys)) {
    stop("Position intervals must identify unique predictor and order pairs in the displayed models.",
         call. = FALSE)
  }
  i <- match(model_keys, keys)
  position$lower <- intervals$lower[i]
  position$upper <- intervals$upper[i]
  position
}

# The predictor's own name, unless the user gives units or a full axis label.
.gdum_axis_label <- function(predictor, gradient_units, labels) {
  if (is.null(gradient_units)) return(labels[[predictor]])
  if (predictor %in% names(gradient_units)) return(gradient_units[[predictor]])
  if (!is.null(names(gradient_units)) || predictor == "Geographic distance") return(labels[[predictor]])
  paste0(labels[[predictor]], " (", gradient_units, ")")
}
