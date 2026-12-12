#' Extract fitted GDUM position and spread effects
#'
#' Evaluate each environmental predictor's fitted I-spline transformation
#' using the training basis and its fitted spread coefficients. The mean
#' pairwise absolute difference in transformed values gives the predictor's
#' contribution to a group's logit dissimilarity.
#'
#' @param model An additive model fitted with [msgdum()].
#' @param n_grid Number of evaluation points per predictor, including the
#'   fitted boundary knots (default 200).
#' @return A list with `position`, `spread` and `rug` data frames and a
#'   `linear` indicator. All frames identify the predictor and order.
#'   For linear position, `position` contains `estimate` per training
#'   standard deviation and `lower` and `upper` placeholders set to `NA`.
#'   For nonlinear position it gives `gradient` and `contribution` for the
#'   fitted site-level function. The `spread` frame gives `gradient` and
#'   `transformation` anchored at the lower fitted boundary. The `rug`
#'   frame gives observed site values in `gradient`.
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
#' model <- msgdum(sim$comm, sim$env, order = 3, n_sets = 250,
#'                 position = "linear", seed = 12)
#' msgdum_effects(model)$position
#' plot(model, type = "gdum")
#' @seealso [multisite-plots], [msgdum_position_design()]
#' @export
msgdum_effects <- function(model, n_grid = 200L) {
  if (!inherits(model, "msgdum") || !inherits(model$engine, "ugdm_position_fit") ||
      isTRUE(model$engine$spread_only)) {
    stop("Supply an additive model fitted with msgdum().", call. = FALSE)
  }
  n_grid <- .set_design_integer(n_grid, "n_grid", 2L)
  design <- model$training$design
  fit <- model$engine
  basis <- design$basis
  predictors <- design$vars
  order <- design$order
  linear <- design$position == "linear"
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
    if (linear) {
      position <- data.frame(predictor = p, order = order,
        estimate = unname(fit$coef[1L + fit$nd + j]), lower = NA_real_, upper = NA_real_)
    } else {
      t <- (z - mean(bounds)) / (diff(bounds) / 2)
      columns <- 1L + fit$nd + 3L * (j - 1L) + seq_len(3L)
      position <- data.frame(predictor = p, order = order, gradient = gradient,
                             contribution = drop(cbind(z, t^2, t^3) %*% fit$coef[columns]))
    }
    rug <- data.frame(predictor = p, order = order, gradient = model$settings$environment[[p]])
    list(position = position, spread = spread, rug = rug)
  })
  result <- lapply(c("position", "spread", "rug"), function(name) {
    do.call(rbind, lapply(pieces, "[[", name))
  })
  stats::setNames(c(result, list(linear)), c("position", "spread", "rug", "linear"))
}

.plot_msgdum_gdum <- function(models, position_intervals, gradient_units) {
  effects <- lapply(models, msgdum_effects)
  linear <- effects[[1L]]$linear
  predictors <- unique(effects[[1L]]$position$predictor)
  if (!all(vapply(effects, function(x) {
    identical(x$linear, linear) && identical(unique(x$position$predictor), predictors)
  }, logical(1)))) {
    stop("Compared models must use the same position form and predictors in the same order.", call. = FALSE)
  }
  orders <- vapply(effects, function(x) x$position$order[1L], integer(1L))
  if (anyDuplicated(orders)) stop("Compared models must have distinct orders.", call. = FALSE)
  bind <- function(name) do.call(rbind, unname(lapply(effects, "[[", name)))
  position <- bind("position")
  spread <- bind("spread")
  rug <- bind("rug")
  if (!is.null(position_intervals)) {
    if (!linear) stop("Position coefficient intervals require linear position models.", call. = FALSE)
    position <- .gdum_position_intervals(position, position_intervals)
  }
  label_order <- function(k) factor(k, levels = orders, labels = paste("Order", orders))
  position$order <- label_order(position$order)
  spread$order <- label_order(spread$order)
  rug$order <- label_order(rug$order)

  gdum_theme <- ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold"),
                   panel.spacing = grid::unit(1, "lines"),
                   plot.title = ggplot2::element_text(face = "bold", size = 12),
                   legend.position = "none")
  position_colour <- "#B7789B"
  spread_colour <- "#32788E"
  curve_rows <- function(data, value, colour, title, y_label, tag, nonnegative = FALSE) {
    rows <- lapply(seq_along(predictors), function(j) {
      predictor <- predictors[j]
      d <- data[data$predictor == predictor, , drop = FALSE]
      sites <- rug[rug$predictor == predictor, , drop = FALSE]
      p <- ggplot2::ggplot(d, ggplot2::aes(.data$gradient, .data[[value]])) +
        ggplot2::geom_line(colour = colour, linewidth = 1.1) +
        ggplot2::geom_rug(data = sites, ggplot2::aes(x = .data$gradient), inherit.aes = FALSE,
                          sides = "b", alpha = .12, linewidth = .25) +
        ggplot2::facet_grid(ggplot2::vars(.data$predictor), ggplot2::vars(.data$order)) +
        ggplot2::labs(x = paste0(predictor, " (", gradient_units, ")"),
                      y = if (j == ceiling(length(predictors) / 2)) y_label,
                      title = if (j == 1L) title, tag = if (j == 1L) tag) +
        gdum_theme
      if (nonnegative) p <- p + ggplot2::scale_y_continuous(
        limits = c(0, NA), expand = ggplot2::expansion(mult = c(0, .05)))
      if (j > 1L) p <- p + ggplot2::theme(strip.text.x = ggplot2::element_blank())
      p
    })
    patchwork::wrap_plots(rows, ncol = 1L)
  }

  if (linear) {
    position$predictor <- factor(position$predictor, levels = rev(predictors))
    p_position <- ggplot2::ggplot(position, ggplot2::aes(.data$estimate, .data$predictor)) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55", linewidth = .5) +
      ggplot2::geom_segment(
        data = position[is.finite(position$lower) & is.finite(position$upper), , drop = FALSE],
        ggplot2::aes(x = .data$lower, xend = .data$upper, yend = .data$predictor),
        colour = position_colour, linewidth = .8
      ) +
      ggplot2::geom_point(colour = position_colour, size = 3) +
      ggplot2::facet_wrap(ggplot2::vars(.data$order), nrow = 1L) +
      ggplot2::labs(x = "Position coefficient", y = NULL, title = "Environmental position", tag = "A") +
      gdum_theme
    caption <- paste("Position coefficients describe changes in logit dissimilarity",
                     "per standard deviation of environmental position.")
  } else {
    p_position <- curve_rows(position, "contribution", position_colour,
                             "Environmental position", "Fitted position contribution", "A")
    caption <- "Position curves show the fitted site-level functions averaged by the model within groups."
  }
  p_spread <- curve_rows(spread, "transformation", spread_colour, "Environmental spread",
                         "Fitted I-spline transformation", "B", nonnegative = TRUE)
  patchwork::wrap_plots(p_position, p_spread, ncol = 1L, heights = if (linear) c(1, 2.7) else c(1, 1)) +
    patchwork::plot_annotation(
      caption = paste(caption, "Spread curves show the fitted monotonic environmental transformations.",
                      sep = "\n"),
      theme = ggplot2::theme(plot.caption = ggplot2::element_text(hjust = 0, size = 9, colour = "grey35"))
    )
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
