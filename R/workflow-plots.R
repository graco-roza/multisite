#' Plot multisite workflow results
#'
#' All methods return editable ggplot objects. The binned effects view averages
#' environmental term contributions for observed groups in each supported bin.
#' The GDUM view is the default for a model and follows the usual display of a
#' generalised dissimilarity model. Spread is shown as rising I-spline curves.
#' Steep sections show where composition changes fastest and the height shows
#' the change over the whole gradient. Dots on a curve mark the observed values,
#' so a section with few dots rests on few sites. Position is shown as a forest plot. The
#' curves of all predictors are drawn together on standardised axes, with one
#' row per order. Nonlinear position, or `overlay = FALSE`, uses one panel per
#' predictor in its own units. Right of zero, groups become more dissimilar as
#' their average increases. Bars and ribbons are bootstrap intervals. For a
#' model from [msgdum_components()] the curves describe total dissimilarity.
#' Use the plot of [msgdum_variance_partition()] for its two parts.
#'
#' LCZD and marginal-loss maps use standard deviations from the panel mean
#' for colour only. Panels are grouped by metric, zeta order and representation.
#' Finite values with a standard deviation of at most `1e-10` in the metric's
#' original units are drawn in the neutral colour. Missing values are grey.
#' Legend colours saturate at two standard deviations. Compare spatial
#' patterns across panels and use quantitative plots to compare magnitudes.
#'
#' `plot(x, type = "surface")` for [lczd()] interpolates between sites, which
#' is easier to read when many sites overlap. Dots are sites. Each cell is a mean of all sites,
#' weighted by a Gaussian function of distance. The smoothing distance is the
#' one that best predicts each site from the others, and is shared by all
#' orders. Colours saturate at one standard deviation of the sites of an order,
#' so compare patterns and not magnitudes between orders. The surface describes
#' regions. It is not a prediction of LCZD for a new site.
#'
#' Cross-validation score plots keep negative scores. Repeated validation
#' displays a boxplot with individual scores superimposed. The numbers on
#' observed-versus-predicted plots are the median fold D² and Pearson r.
#'
#' Figures contain no explanatory text, so that it can be written in the
#' caption of a document.
#'
#' @param x Output from [zeta_diversity()], [zeta_species()], [zeta_partition()],
#'   [zeta_gradient()], [lczd()], [local_retention()], [local_marginal()],
#'   [msgdum()], [msgdum_cv()] or [msgdum_importance()].
#' @param type What to plot. For diversity use `"decline"` or `"retention"`.
#'   For species use `"shared"`, `"dissimilarity"` or `"occupancy"`, which shows
#'   the local abundance and the occupancy of every taxon, with points sized by
#'   its share of shared composition. For a partition use
#'   `"composition"` for stacked bars (default) or `"dissimilarity"` for
#'   component trajectories and dashed total dissimilarity. For
#'   [zeta_gradient()] use `"components"` (default) for occupancy-associated
#'   dissimilarity and abundance heterogeneity, or `"share"` for the part of
#'   dissimilarity due to abundance heterogeneity. For LCZD use
#'   `"sites"` or `"surface"`, a map interpolated between sites. For marginal loss
#'   use `"sites"`, `"profile"`, `"components"` or `"map"`. The default is
#'   `"sites"` at a single order and `"profile"` for several orders. Maps
#'   require coordinates. For a model use `"gdum"` (position effects and one
#'   curve per predictor, the default), `"effects"` (binned contributions) or
#'   `"observed"` (observed against predicted dissimilarity). For
#'   cross-validation use `"scores"` or `"observed"`.
#' @param top Maximum number of taxa to show, or to name with
#'   `type = "occupancy"` (default 12).
#' @param highlight For `type = "occupancy"`, optional names of other taxa to name.
#' @param outline For an LCZD surface, optional polygons that limit and outline
#'   the map: a data frame with `x` and `y`, or `long` and `lat`, in the units of
#'   the coordinates, and `group` for several polygons. The result of
#'   [ggplot2::map_data()] works directly. Without it, only areas near sites are
#'   coloured.
#' @param sites Site IDs for local retention or marginal loss. By default
#'   show every site.
#' @param conditional For local retention, plot the ratio to pairwise
#'   retention from order two onwards. Defaults to `FALSE`. A profile with
#'   zero pairwise retention is undefined under this transformation.
#' @param bins Number of bins for each environmental display (default 14).
#' @param min_sets Minimum distinct positive-weight groups per plotted bin
#'   (default five).
#' @param scales For observed-versus-predicted plots, `"free"` (default)
#'   matches both axes to the values within each component and order.
#'   `"fixed"` sets both axes to zero through one.
#' @param density For observed-versus-predicted plots, use weighted square-bin
#'   density (`TRUE`, default) or draw individual predictions (`FALSE`).
#' @param compare For `type = "gdum"`, an optional list of additional additive
#'   models at distinct orders with the same predictors and position form.
#' @param position_intervals For a GDUM plot with linear position, optional
#'   interval limits supplied as a data frame with `predictor`, `order`,
#'   `lower` and `upper` columns, shown instead of those of [msgdum_effects()].
#' @param gradient_units Optional axis labels for the predictor curves: a named
#'   vector of full labels such as `c(TP = "Total phosphorus (ug/L)")`, or one
#'   unit for all predictors. By default each axis has the predictor's name.
#' @param uncertainty Optional result of [msgdum_bootstrap()] for the displayed
#'   models. Adds spread intervals to a compact GDUM plot, and sets the level of
#'   the position intervals.
#' @param predictor_labels Optional named display labels for the predictors
#'   in the compact GDUM plot and in plots of [msgdum_variance_partition()].
#' @param overlay For `type = "gdum"`, draw the curves of all predictors in one
#'   panel (`TRUE`) or in one panel per predictor (`FALSE`). By default, curves
#'   are drawn together when position is linear.
#' @param standardise For `type = "gdum"`, standardise the effects for the number
#'   of sites in a group, so that zeta orders of the same dataset can be compared
#'   on common axes (default `FALSE`). See [msgdum_effects()].
#' @param ... Additional arguments reserved for the generic.
#' @returns A ggplot object.
#' @examples
#' data(epa_lakes)
#' plot(zeta_diversity(epa_lakes$community), type = "retention")
#' @name multisite-plots
NULL

#' @importFrom rlang .data
.multisite_theme <- function() {
  ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(plot.title.position = "plot",
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   strip.text = ggplot2::element_text(face = "bold", colour = "#164B38"),
                   axis.title = ggplot2::element_text(colour = "#263A33"),
                   legend.position = "bottom")
}

.component_colours <- c(
  "Shared composition" = "#C5C9CD",
  "Occupancy-associated" = "#D5AC64",
  "Abundance heterogeneity" = "#5083B1",
  "Total dissimilarity" = "#252525"
)

.component_labels <- c(shared = "Shared composition", occupancy = "Occupancy-associated",
                       heterogeneity = "Abundance heterogeneity", total = "Total dissimilarity")

.component_plot_colours <- stats::setNames(unname(.component_colours[.component_labels]),
                                           names(.component_labels))

#' @rdname multisite-plots
#' @export
plot.zeta_diversity <- function(x, type = c("decline", "retention"), ...) {
  type <- match.arg(type)
  quantity <- if (type == "decline") "zeta" else "retention"
  axis <- if (type == "retention") "Retention ratio" else switch(attr(x, "representation"),
    incidence = "Mean shared richness", abundance = "Shared relative abundance",
    dominance = "Mean shared dominant richness")
  if (type == "decline") {
    normalization <- attr(x, "normalization")
    if (!is.null(normalization)) {
      axis <- switch(normalization, sorensen = "S\u00f8rensen similarity",
                     simpson = "Simpson similarity", jaccard = "Jaccard similarity")
    } else if (isTRUE(attr(x, "rescaled"))) {
      axis <- "Zeta relative to order one"
    }
  }
  d <- x[is.finite(x[[quantity]]), , drop = FALSE]
  ggplot2::ggplot(d, ggplot2::aes(x = .data$order, y = .data[[quantity]])) +
    ggplot2::geom_line(colour = "#226866", linewidth = .8) +
    ggplot2::geom_point(colour = "#164B38", size = 2) +
    ggplot2::labs(x = "Zeta order", y = axis) + .multisite_theme()
}

#' @rdname multisite-plots
#' @export
plot.zeta_species <- function(x, type = c("shared", "dissimilarity", "occupancy"), top = 12L, highlight = NULL, ...) {
  type <- match.arg(type)
  top <- .set_design_integer(top, "top")
  if (type == "occupancy") return(.occupancy_plot(as.data.frame(x), top, highlight))
  quantity <- if (type == "shared") "expected_minimum" else "dissimilarity"
  d <- utils::head(x[order(x[[quantity]], decreasing = TRUE), ], top)
  d$species <- gsub("_", " ", d$species, fixed = TRUE)
  d$species <- factor(d$species, levels = rev(unique(d$species)))
  label <- if (type == "shared") "Contribution to shared composition" else "Contribution to dissimilarity"
  ggplot2::ggplot(d, ggplot2::aes(x = .data[[quantity]], y = .data$species)) +
    ggplot2::geom_col(fill = "#226866", width = .74) +
    ggplot2::labs(x = label, y = NULL) + .multisite_theme()
}

# Local abundance against occupancy, with the share of shared composition as size.
.occupancy_plot <- function(d, top, highlight) {
  if (all(is.na(d$local_abundance))) stop("This plot needs `type = \"abundance\"` in zeta_species().", call. = FALSE)
  if (!all(highlight %in% d$species)) stop("`highlight` must contain names of taxa.", call. = FALSE)
  d <- d[d$occupancy > 0, ]
  total <- sum(d$expected_minimum)
  d$share <- if (total > 0) d$expected_minimum / total else 0
  d$name <- gsub("_", " ", d$species, fixed = TRUE)
  d <- d[order(d$share), ]
  named <- utils::tail(d[d$share > 0, ], top)
  other <- d[d$species %in% setdiff(highlight, named$species), ]
  y <- log10(range(d$local_abundance))
  # Names of the main taxa are listed to the right, joined to their points.
  named$at <- 10^.spread_labels(log10(named$local_abundance), .065 * diff(y))
  colour <- .component_plot_colours[["heterogeneity"]]
  ggplot2::ggplot(d, ggplot2::aes(.data$occupancy, .data$local_abundance)) +
    ggplot2::geom_point(data = d[d$share < .001, ], colour = "grey72", size = .7) +
    ggplot2::geom_point(data = d[d$share >= .001, ], ggplot2::aes(size = .data$share), shape = 21, fill = colour,
                        colour = "white", stroke = .25, alpha = .8) +
    ggplot2::geom_segment(data = named, ggplot2::aes(xend = 1.07, yend = .data$at), colour = "grey65", linewidth = .25) +
    ggplot2::geom_text(data = named, ggplot2::aes(x = 1.09, y = .data$at, label = .data$name), hjust = 0, size = 3) +
    ggplot2::geom_text(data = other, ggplot2::aes(label = .data$name), hjust = -.08, size = 3) +
    ggplot2::scale_x_continuous(labels = scales::label_percent(), breaks = seq(0, 1, .25), limits = c(0, 1.12 + .036 * max(0, nchar(named$name))), expand = c(.02, 0)) +
    ggplot2::scale_y_log10(labels = scales::label_percent(drop0trailing = TRUE)) +
    ggplot2::scale_size_area(max_size = 9, limits = c(0, 1), breaks = c(.01, .1, .3), labels = scales::label_percent()) +
    ggplot2::labs(x = "Sites occupied", y = "Relative abundance where present", size = "Share of shared composition") +
    .multisite_theme()
}

#' @rdname multisite-plots
#' @export
plot.zeta_partition <- function(x, ..., type = c("composition", "dissimilarity")) {
  type <- match.arg(type)
  composition <- type == "composition"
  labels <- .component_labels[if (composition) c("shared", "occupancy", "heterogeneity") else
    c("occupancy", "heterogeneity", "total")]
  d <- data.frame(order = rep(x$order, 3L),
                  component = factor(rep(unname(labels), each = nrow(x)), levels = labels),
                  fraction = if (composition) c(x$C, x$O, x$H) else c(x$O, x$H, x$O + x$H))
  if (composition) {
    p <- ggplot2::ggplot(d, ggplot2::aes(x = factor(.data$order), y = .data$fraction, fill = .data$component)) +
      ggplot2::geom_col(width = .68, position = ggplot2::position_stack(reverse = TRUE)) +
      ggplot2::scale_fill_manual(values = .component_colours) +
      ggplot2::labs(y = "Proportion of composition", fill = NULL) +
      ggplot2::guides(fill = ggplot2::guide_legend(nrow = 2))
  } else {
    p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$order, y = .data$fraction, colour = .data$component)) +
      ggplot2::geom_line(ggplot2::aes(linetype = .data$component), linewidth = .8) +
      ggplot2::geom_point(size = 2) +
      ggplot2::scale_x_continuous(breaks = sort(unique(x$order))) +
      ggplot2::scale_colour_manual(values = .component_colours) +
      ggplot2::scale_linetype_manual(values = stats::setNames(c("solid", "solid", "dashed"), labels)) +
      ggplot2::labs(y = "Dissimilarity", colour = NULL, linetype = NULL)
  }
  p + ggplot2::scale_y_continuous(labels = scales::label_percent(),
                                  expand = ggplot2::expansion(mult = c(0, .02))) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(x = "Zeta order") + .multisite_theme()
}

.local_map_data <- function(x, value, metric, representation = "") {
  maps <- as.data.frame(x)
  maps$value <- value
  maps$metric <- metric
  maps$representation <- representation
  maps
}

.local_spatial_colours <- function(maps, tolerance = 1e-10) {
  maps$spatial_z <- NA_real_
  maps$annotation <- NA_character_
  panels <- split(seq_len(nrow(maps)), list(maps$metric, maps$order, maps$representation),
                  drop = TRUE)
  for (rows in panels) {
    valid <- rows[is.finite(maps$value[rows])]
    if (!length(valid)) {
      maps$annotation[rows] <- "No available values"
    } else {
      values <- maps$value[valid]
      spread <- if (length(valid) > 1L) stats::sd(values) else 0
      if (spread > tolerance) {
        maps$spatial_z[valid] <- (values - mean(values)) / spread
      } else {
        maps$spatial_z[valid] <- 0
        maps$annotation[rows] <- "No spatial variation"
      }
    }
  }
  maps
}

.local_spatial_scale <- function(aesthetic, limit = 2) {
  gradient <- switch(aesthetic, fill = ggplot2::scale_fill_gradient2,
                     colour = ggplot2::scale_colour_gradient2)
  gradient(low = "#5083B1", mid = "#F4F4F4", high = "#B44C43",
           midpoint = 0, limits = c(-limit, limit), oob = scales::squish,
           breaks = c(-limit, 0, limit), labels = c("Below average", "Average", "Above average"),
           name = NULL, na.value = "#ABAFB4",
           guide = ggplot2::guide_colourbar(barwidth = ggplot2::unit(85, "mm"),
                                            barheight = ggplot2::unit(3, "mm")))
}

.local_spatial_plot <- function(maps, lonlat = FALSE, tile_size = NULL) {
  maps <- .local_spatial_colours(maps)
  panel <- ifelse(nzchar(maps$representation),
                  paste(maps$metric, maps$representation, sep = " \u00b7 "), maps$metric)
  maps$panel <- factor(panel, levels = unique(panel))
  maps$order_label <- factor(paste("Order", maps$order),
                             levels = paste("Order", sort(unique(maps$order))))
  notes <- unique(maps[!is.na(maps$annotation), c("panel", "order_label", "annotation")])
  notes$x <- rep(mean(range(maps$x)), nrow(notes))
  notes$y <- rep(mean(range(maps$y)), nrow(notes))

  p <- ggplot2::ggplot(maps, ggplot2::aes(x = .data$x, y = .data$y))
  if (is.null(tile_size)) {
    p <- p + ggplot2::geom_point(ggplot2::aes(colour = .data$spatial_z), size = 2.8) +
      .local_spatial_scale("colour")
  } else {
    p <- p + ggplot2::geom_tile(ggplot2::aes(fill = .data$spatial_z),
                                width = tile_size, height = tile_size) +
      .local_spatial_scale("fill")
  }
  p +
    ggplot2::geom_text(data = notes, ggplot2::aes(label = .data$annotation),
                        colour = "#252525", size = 3.1) +
    ggplot2::facet_grid(rows = ggplot2::vars(.data$order_label),
                        cols = ggplot2::vars(.data$panel), switch = "y") +
    ggplot2::coord_fixed(ratio = if (lonlat) 1 / cos(mean(maps$y) * pi / 180) else 1) +
    ggplot2::theme_void(base_size = 12) +
    ggplot2::theme(legend.position = "bottom",
                   strip.text = ggplot2::element_text(face = "bold", colour = "#252525"),
                   panel.spacing = ggplot2::unit(3, "mm"),
                   plot.margin = ggplot2::margin(5, 5, 5, 5),
                   plot.caption = ggplot2::element_text(hjust = 0))
}

# Positions in which straight-line distance follows distance on the ground.
.map_positions <- function(x, y, lonlat) {
  if (!lonlat) return(cbind(x, y))
  a <- pi / 180
  6371 * cbind(cos(y * a) * cos(x * a), cos(y * a) * sin(x * a), sin(y * a))
}

.squared_distances <- function(a, b) {
  pmax(outer(rowSums(a^2), rowSums(b^2), `+`) - 2 * tcrossprod(a, b), 0)
}

# Gaussian weights. Subtracting the smallest distance avoids empty weights far
# from every site and does not change the weighted mean.
.kernel_weights <- function(d2, bandwidth) {
  w <- exp(-(d2 - apply(d2, 1L, min)) / (2 * bandwidth^2))
  w / rowSums(w)
}

# Smoothing distance with the smallest error when every site is predicted from
# the others. All columns of `values` share it, so maps can be compared.
.surface_bandwidth <- function(positions, values, max_sites = 2000L) {
  n <- nrow(positions)
  use <- unique(round(seq(1, n, length.out = min(n, max_sites))))
  d2 <- .squared_distances(positions[use, , drop = FALSE], positions)
  d2[cbind(seq_along(use), use)] <- Inf
  nearest <- sqrt(apply(d2, 1L, min))
  extent <- sqrt(max(d2[is.finite(d2)]))
  start <- max(stats::median(nearest), extent / 500)
  candidates <- exp(seq(log(start), log(max(extent / 3, start)), length.out = 25L))
  error <- vapply(candidates, function(h) {
    mean((values[use, , drop = FALSE] - .kernel_weights(d2, h) %*% values)^2)
  }, 0)
  candidates[which.min(error)]
}

# Even-odd rule over all rings of an outline.
.inside_outline <- function(x, y, outline) {
  inside <- logical(length(x))
  for (ring in split(outline[c("x", "y")], outline$group)) {
    a <- ring
    b <- ring[c(nrow(ring), seq_len(nrow(ring) - 1L)), ]
    for (i in which(a$y != b$y)) {
      cross <- (a$y[i] > y) != (b$y[i] > y)
      cross[cross] <- x[cross] < (b$x[i] - a$x[i]) * (y[cross] - a$y[i]) / (b$y[i] - a$y[i]) + a$x[i]
      inside <- xor(inside, cross)
    }
  }
  inside
}

.map_outline <- function(outline) {
  if (is.null(outline)) return(NULL)
  outline <- as.data.frame(outline)
  if (all(c("long", "lat") %in% names(outline))) {
    outline$x <- outline$long
    outline$y <- outline$lat
  }
  if (!all(c("x", "y") %in% names(outline))) {
    stop("Supply `outline` as a data frame with `x` and `y` (or `long` and `lat`), and `group` for several polygons.",
         call. = FALSE)
  }
  if (is.null(outline$group)) outline$group <- 1L
  outline[c("x", "y", "group")]
}

.lczd_surface_plot <- function(x, outline, cells = 240L) {
  lonlat <- isTRUE(attr(x, "lonlat"))
  outline <- .map_outline(outline)
  orders <- sort(unique(x$order))
  first <- x[x$order == orders[1L], , drop = FALSE]
  if (nrow(first) < 10L) stop("A surface needs at least ten sites. Use type = \"sites\".", call. = FALSE)
  # Standard deviations of the sites from their mean, within each order.
  z <- vapply(orders, function(k) {
    d <- x[x$order == k, , drop = FALSE]
    v <- .local_spatial_colours(.local_map_data(d, d$LCZD, "LCZD"))$spatial_z
    v[match(first$site, d$site)]
  }, numeric(nrow(first)))
  if (anyNA(z)) stop("LCZD is not available for every site at these orders.", call. = FALSE)
  positions <- .map_positions(first$x, first$y, lonlat)
  bandwidth <- .surface_bandwidth(positions, z)

  ratio <- if (lonlat) 1 / cos(mean(first$y) * pi / 180) else 1
  across <- range(first$x, outline$x)
  up <- range(first$y, outline$y)
  size <- max(diff(across), diff(up) * ratio) / cells
  grid <- expand.grid(x = seq(across[1L], across[2L] + size, by = size),
                      y = seq(up[1L], up[2L] + size / ratio, by = size / ratio))
  if (!is.null(outline)) grid <- grid[.inside_outline(grid$x, grid$y, outline), , drop = FALSE]
  target <- .map_positions(grid$x, grid$y, lonlat)
  if (is.null(outline)) {
    # Without an outline, leave blank what lies far from every site.
    gap <- RANN::nn2(positions, k = 2L)$nn.dists[, 2L]
    near <- RANN::nn2(positions, target, k = 1L)$nn.dists[, 1L] <= max(bandwidth, stats::quantile(gap, .95))
    grid <- grid[near, , drop = FALSE]
    target <- target[near, , drop = FALSE]
  }
  if (!nrow(grid)) stop("No part of `outline` can be filled. Check that it uses the units of the coordinates.", call. = FALSE)
  blocks <- split(seq_len(nrow(grid)), ceiling(seq_len(nrow(grid)) * as.numeric(nrow(first)) / 5e6))
  surface <- do.call(rbind, lapply(blocks, function(b) {
    .kernel_weights(.squared_distances(target[b, , drop = FALSE], positions), bandwidth) %*% z
  }))
  label <- function(k) factor(paste("Order", k), paste("Order", orders))
  d <- data.frame(x = grid$x, y = grid$y, order_label = label(rep(orders, each = nrow(grid))), value = c(surface))
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y)) +
    ggplot2::geom_raster(ggplot2::aes(fill = .data$value)) +
    ggplot2::geom_point(data = first, size = .5, alpha = .45, stroke = 0, colour = "#252525")
  if (!is.null(outline)) {
    p <- p + ggplot2::geom_polygon(data = outline, ggplot2::aes(group = .data$group), fill = NA,
                                   colour = "grey45", linewidth = .3)
  }
  p + ggplot2::facet_wrap(~order_label) +
    .local_spatial_scale("fill", limit = 1) + ggplot2::coord_fixed(ratio = ratio) +
    ggplot2::theme_void(base_size = 12) +
    ggplot2::theme(legend.position = "bottom", strip.text = ggplot2::element_text(face = "bold", colour = "#252525"),
                   panel.spacing = ggplot2::unit(3, "mm"), plot.margin = ggplot2::margin(5, 5, 5, 5))
}

#' @rdname multisite-plots
#' @export
plot.lczd <- function(x, type = c("sites", "surface"), ..., outline = NULL) {
  type <- match.arg(type)
  if (type == "surface") {
    if (!all(c("x", "y") %in% names(x))) stop("Supply coordinates to lczd() to draw a surface.", call. = FALSE)
    return(.lczd_surface_plot(x, outline))
  }
  if (all(c("x", "y") %in% names(x))) {
    return(.local_spatial_plot(.local_map_data(x, x$LCZD, "LCZD"),
                               lonlat = isTRUE(attr(x, "lonlat"))))
  }
  d <- x[is.finite(x$LCZD), , drop = FALSE]
  d$site <- stats::reorder(factor(d$site), d$LCZD)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$LCZD, y = .data$site)) +
    ggplot2::geom_vline(xintercept = 1 / length(unique(x$site)),
                        colour = "grey55", linetype = "dashed") +
    ggplot2::geom_point(colour = "#226866") +
    ggplot2::labs(x = "LCZD (share of dissimilarity)", y = "Site")
  if (length(unique(x$order)) > 1L) p <- p + ggplot2::facet_wrap(~order)
  p + .multisite_theme()
}

#' @rdname multisite-plots
#' @export
plot.local_retention <- function(x, sites = NULL, ..., conditional = FALSE) {
  ids <- x$summary$site
  if (is.null(sites)) sites <- ids
  at <- match(sites, ids)
  if (!length(at) || anyNA(at)) stop("Choose site IDs from the local retention summary.", call. = FALSE)
  orders <- seq_len(ncol(x$profile))
  profile <- x$profile[at, , drop = FALSE]
  if (conditional) {
    if (length(orders) < 2L) stop("Conditional retention requires order two.", call. = FALSE)
    pairwise <- profile[, 2L]
    profile <- profile[, -1L, drop = FALSE] / ifelse(pairwise > 0, pairwise, NA_real_)
    orders <- orders[-1L]
  }
  d <- data.frame(site = rep(as.character(sites), length(orders)),
                  order = rep(orders, each = length(at)),
                  shared = as.vector(profile))
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$order, y = .data$shared, group = .data$site))
  if (conditional && length(orders) == 1L) {
    p <- p + ggplot2::geom_point(ggplot2::aes(colour = .data$site), na.rm = TRUE)
  } else if (length(at) <= 6L) {
    p <- p + ggplot2::geom_line(ggplot2::aes(colour = .data$site), linewidth = .75,
                               na.rm = conditional) +
      ggplot2::scale_colour_manual(values = c("#226866", "#AE7336", "#557948", "#6F659A", "#346C93", "#8F4D59"))
  } else {
    p <- p + ggplot2::geom_line(colour = "#226866", alpha = .3, na.rm = conditional)
  }
  axis <- if (conditional) "Retention relative to order two" else "Shared fraction of focal community"
  p + ggplot2::labs(x = "Zeta order", y = axis, colour = "Site") +
    .multisite_theme()
}

#' @rdname multisite-plots
#' @export
plot.local_marginal <- function(x, type = NULL, sites = NULL, ...) {
  if (!is.null(sites) && (!length(sites) || any(!sites %in% x$site))) {
    stop("Choose site IDs from the marginal results.", call. = FALSE)
  }
  d <- if (is.null(sites)) x else x[x$site %in% sites, , drop = FALSE]
  multiple <- length(unique(d$order)) > 1L
  if (is.null(type)) type <- if (multiple) "profile" else "sites"
  type <- match.arg(type, c("sites", "profile", "components", "map"))
  abundance <- identical(attr(x, "representation"), "abundance")
  axis <- if (abundance) "Marginal loss of relative abundance" else "Marginal loss of shared richness"
  format <- if (abundance) scales::label_percent() else ggplot2::waiver()
  palette <- stats::setNames(.component_plot_colours[c("occupancy", "heterogeneity", "total")],
                            c("Occurrence-associated", "Abundance-associated", "Total marginal loss"))
  total_colour <- palette[["Total marginal loss"]]
  if (type == "map") {
    if (!all(c("x", "y") %in% names(d))) stop("Supply coordinates to map marginal loss.", call. = FALSE)
    representation <- if (abundance) "Abundance" else "Incidence"
    maps <- .local_map_data(d, d$marginal, "Marginal loss", representation)
    return(.local_spatial_plot(maps, lonlat = isTRUE(attr(x, "lonlat"))))
  }
  d$site <- stats::reorder(factor(d$site), d$marginal)
  if (type == "sites") {
    p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$marginal, y = .data$site)) +
      ggplot2::geom_point(colour = total_colour) +
      ggplot2::scale_x_continuous(labels = format) + ggplot2::labs(x = axis, y = "Site")
    if (multiple) p <- p + ggplot2::facet_wrap(~order, labeller = ggplot2::label_both)
    return(p + .multisite_theme())
  }
  if (type == "components") {
    components <- names(palette)[1:2]
    d <- rbind(transform(d, component = components[1L], marginal = d$occupancy),
               transform(d, component = components[2L], marginal = d$heterogeneity))
    d$component <- factor(d$component, levels = components)
    if (!multiple) {
      return(ggplot2::ggplot(d, ggplot2::aes(x = .data$marginal, y = .data$site, fill = .data$component)) +
        ggplot2::geom_col() + ggplot2::scale_fill_manual(values = palette) +
        ggplot2::scale_x_continuous(labels = format) +
        ggplot2::labs(x = axis, y = "Site", fill = NULL) + .multisite_theme())
    }
  }
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$order, y = .data$marginal, group = .data$site)) +
    ggplot2::scale_y_continuous(labels = format) + ggplot2::labs(x = "Zeta order", y = axis, linetype = "Site")
  paint <- if (type == "components") ggplot2::aes(colour = .data$component) else NULL
  if (multiple) {
    if (length(unique(d$site)) <= 6L) p <- p + ggplot2::aes(linetype = .data$site)
    p <- if (type == "components") p + ggplot2::geom_line(paint, linewidth = .7, alpha = .65) else
      p + ggplot2::geom_line(colour = total_colour, linewidth = .7, alpha = .65)
  } else {
    p <- p + ggplot2::geom_point(colour = total_colour)
  }
  if (type == "components") {
    p <- p + ggplot2::facet_wrap(~component) + ggplot2::scale_colour_manual(values = palette, guide = "none")
  }
  p + .multisite_theme()
}

.msgdum_component_labels <- function() {
  ggplot2::as_labeller(.component_labels)
}

.msgdum_observed_plot <- function(d, title, scores = NULL, scales = "free", density = TRUE) {
  scales <- match.arg(scales, c("free", "fixed"))
  .coverage_flag(density, "density")
  if (!"weight" %in% names(d)) d$weight <- 1
  if (!"order" %in% names(d)) d$order <- NA_integer_
  keys <- unique(d[c("order", "component")])
  keys <- keys[order(keys$order, match(keys$component, names(.component_labels))), , drop = FALSE]
  multiple_orders <- length(unique(keys$order)) > 1L
  median_label <- function(x) {
    x <- x[is.finite(x)]
    if (length(x)) sprintf("%.2f", stats::median(x)) else "NA"
  }
  panels <- lapply(seq_len(nrow(keys)), function(i) {
    component <- keys$component[i]
    k <- keys$order[i]
    panel <- d[d$component == component & (is.na(k) | d$order == k), , drop = FALSE]
    limits <- c(0, 1)
    values <- c(panel$observed, panel$predicted)
    if (scales == "free" && any(is.finite(values))) {
      bounds <- range(values, finite = TRUE)
      pad <- max(.05 * diff(bounds), 1e-6)
      limits <- pmin(1, pmax(0, bounds + c(-pad, pad)))
    }
    label <- unname(.component_labels[component])
    if (multiple_orders) label <- paste("Order", k, "|", label)
    note <- NULL
    if (!is.null(scores)) {
      selected <- scores$component == component
      if ("order" %in% names(scores) && !is.na(k)) selected <- selected & scores$order == k
      note <- paste("D\u00b2", median_label(scores$D2[selected]),
                    "  |  r", median_label(scores$pearson[selected]))
    }
    p <- ggplot2::ggplot(panel, ggplot2::aes(x = .data$observed, y = .data$predicted))
    if (density) {
      width <- diff(limits) / 40
      p <- p + ggplot2::geom_tile(data = .weighted_bins(panel, width),
          ggplot2::aes(fill = .data$weight), width = width, height = width) +
        ggplot2::scale_fill_gradient(low = "#DEECE6", high = "#164B38", trans = "sqrt",
                                    limits = c(0, 1), breaks = c(0, .25, 1),
                                    labels = scales::label_percent(),
                                    name = "Relative bin weight")
    } else {
      p <- p + ggplot2::geom_point(colour = .component_plot_colours[[component]], alpha = .3,
                                   size = 1.3, na.rm = TRUE)
    }
    p + ggplot2::geom_abline(linetype = "dashed", colour = "grey50", linewidth = .45) +
      ggplot2::coord_equal(xlim = limits, ylim = limits, expand = FALSE) +
      ggplot2::scale_x_continuous(labels = scales::label_percent(), n.breaks = 4) +
      ggplot2::scale_y_continuous(labels = scales::label_percent(), n.breaks = 4) +
      ggplot2::labs(x = "Observed dissimilarity", y = "Predicted dissimilarity",
                    title = label, subtitle = note) +
      .multisite_theme() +
      ggplot2::theme(plot.title = ggplot2::element_text(size = 11, face = "bold"),
                     plot.subtitle = ggplot2::element_text(size = 10))
  })
  if (length(panels) == 1L) {
    return(panels[[1L]] + ggplot2::labs(title = title))
  }
  patchwork::wrap_plots(panels, ncol = length(unique(keys$component)),
    guides = "collect") + patchwork::plot_annotation(title = title) &
    ggplot2::theme(legend.position = "bottom")
}

#' @rdname multisite-plots
#' @export
plot.msgdum <- function(x, type = NULL, bins = 14L, min_sets = 5L, ...,
                        scales = c("free", "fixed"), density = TRUE,
                        compare = NULL, position_intervals = NULL, gradient_units = NULL,
                        uncertainty = NULL, predictor_labels = NULL,
                        overlay = NULL, standardise = FALSE) {
  component <- !is.null(x$settings$architecture)
  if (is.null(type)) type <- if (identical(x$settings$model, "spread_only")) "observed" else "gdum"
  type <- match.arg(type, c("gdum", "effects", "observed"))
  if (type == "gdum") {
    if (!is.null(compare) && (!is.list(compare) || inherits(compare, "msgdum"))) {
      stop("Supply additional models as a list in compare.", call. = FALSE)
    }
    if (!is.null(uncertainty) && !is.null(position_intervals)) {
      stop("Supply either uncertainty or position_intervals.", call. = FALSE)
    }
    return(.plot_msgdum_gdum(c(list(x), compare), position_intervals, gradient_units,
                             uncertainty, predictor_labels, overlay, standardise))
  }
  if (type == "observed") {
    return(.msgdum_observed_plot(.msgdum_observed(x), "Predictions for the fitted groups",
                                 scales = match.arg(scales), density = density))
  }
  if (component) stop("Use type = 'gdum' or 'observed' for a component model.", call. = FALSE)
  bins <- .set_design_integer(bins, "bins", 2L)
  min_sets <- .set_design_integer(min_sets, "min_sets")
  d <- .msgdum_effects(x, bins, min_sets)
  if (!nrow(d)) stop("No environmental bins met min_sets. Use fewer bins or plot observed values.", call. = FALSE)
  lines <- d[duplicated(d$segment) | duplicated(d$segment, fromLast = TRUE), , drop = FALSE]
  ggplot2::ggplot(d, ggplot2::aes(x = .data$gradient, y = .data$contribution, linetype = .data$term)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = .35, colour = "grey70") +
    ggplot2::geom_line(data = lines, ggplot2::aes(group = .data$segment), linewidth = .8,
                       colour = .component_plot_colours[["total"]]) +
    ggplot2::geom_point(size = 1.75, colour = .component_plot_colours[["total"]]) +
    ggplot2::facet_wrap(ggplot2::vars(.data$predictor, .data$term), scales = "free_x", ncol = 2) +
    ggplot2::scale_linetype_manual(values = c("Position" = "solid", "Spread" = "longdash"), guide = "none") +
    ggplot2::labs(x = "Group mean (position) or mean pairwise difference (spread)",
                  y = "Contribution to logit dissimilarity") + .multisite_theme()
}

# Weight in square bins, relative to the fullest bin.
.weighted_bins <- function(d, width) {
  d <- d[is.finite(d$observed) & is.finite(d$predicted), , drop = FALSE]
  centre <- function(x) (floor(x / width) + .5) * width
  if (!nrow(d)) return(d)
  bins <- stats::aggregate(list(weight = d$weight),
                           list(observed = centre(d$observed), predicted = centre(d$predicted)), sum)
  bins$weight <- bins$weight / max(bins$weight)
  bins
}

.msgdum_observed <- function(x) {
  observed <- x$training$response
  predicted <- stats::predict(x)
  d <- if (is.null(x$settings$architecture)) {
    data.frame(component = "total", observed = observed, predicted = predicted)
  } else do.call(rbind, lapply(colnames(observed), function(name) {
    data.frame(component = name, observed = observed[, name], predicted = predicted[[name]])
  }))
  d$weight <- rep_len(x$training$weights, nrow(d))
  d
}

.msgdum_effects <- function(x, bins, min_sets) {
  d <- x$training$design
  features <- x$settings$environment
  layout <- .position_layout(d, x$engine$has_distance)
  idx <- d$idx
  weights <- x$training$weights
  keep <- weights > 0
  keys <- apply(idx, 1L, function(set) paste(sort(set), collapse = ","))
  pos_span <- if (d$position == "linear") 1L else 3L
  average <- function(value, fit, predictor, term) {
    breaks <- unique(seq(min(value), max(value), length.out = bins + 1L))
    bucket <- if (length(breaks) > 1L) cut(value, breaks, include.lowest = TRUE, labels = FALSE) else rep(1L, length(value))
    rows <- split(which(keep), bucket[keep])
    group <- rows[lengths(lapply(rows, function(i) unique(keys[i]))) >= min_sets]
    if (!length(group)) return(NULL)
    weighted <- function(z) vapply(group, function(i) stats::weighted.mean(z[i], weights[i]), numeric(1L))
    segment <- cumsum(c(TRUE, diff(as.integer(names(group))) != 1L))
    data.frame(predictor = predictor, term = term, gradient = weighted(value),
               contribution = weighted(fit), segment = paste(predictor, term, segment))
  }
  pieces <- lapply(seq_along(features), function(j) {
    value <- features[[j]]
    centred <- value - mean(value)
    raw <- mean_pair_isp_cpp(matrix(centred, ncol = 1L), centred, idx)[, 1L]
    centre <- rowMeans(matrix(value[idx], nrow(idx)))
    s <- layout$dir[3L * (j - 1L) + seq_len(3L)]
    p <- layout$pos[pos_span * (j - 1L) + seq_len(pos_span)]
    term <- function(i) drop(layout$X[, i, drop = FALSE] %*% x$engine$coef[i])
    rbind(average(raw, term(s), names(features)[j], "Spread"),
          average(centre, term(p), names(features)[j], "Position"))
  })
  out <- do.call(rbind, pieces)
  if (is.null(out)) return(data.frame())
  out$term <- factor(out$term, levels = c("Spread", "Position"))
  out
}

#' @rdname multisite-plots
#' @export
plot.msgdum_cv <- function(x, type = c("scores", "observed"), ...,
                           scales = c("free", "fixed"), density = TRUE) {
  if (match.arg(type) == "observed") {
    predictions <- x$predictions
    if (!is.null(x$order) && !"order" %in% names(predictions)) predictions$order <- x$order
    return(.msgdum_observed_plot(predictions, "Cross-validated predictions", x$scores,
                                 match.arg(scales), density))
  }
  d <- x$scores[is.finite(x$scores$D2), , drop = FALSE]
  repeated <- x$method == "repeated_random"
  d$group <- factor(if (x$repeats > 1L && !repeated) d$repeat_id else d$fold)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$group, y = .data$D2)) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50")
  if (x$repeats > 1L) {
    p <- p + ggplot2::geom_boxplot(fill = "#C7DBCD", colour = "#164B38", outlier.shape = NA)
  }
  p <- p + ggplot2::geom_point(colour = "#226866", alpha = .75, size = 2)
  if (length(unique(d$component)) > 1L) {
    p <- p + ggplot2::facet_wrap(~component, labeller = .msgdum_component_labels())
  }
  axis <- if (repeated) "Repeated random splits" else
    if (x$repeats > 1L) "Validation partition" else "Validation fold"
  if (repeated) p <- p + ggplot2::scale_x_discrete(breaks = NULL)
  p + ggplot2::labs(x = axis, y = "Cross-validated explained deviance") + .multisite_theme()
}

#' @rdname multisite-plots
#' @export
plot.msgdum_importance <- function(x, ...) {
  d <- x$predictors[is.finite(x$predictors$absolute), , drop = FALSE]
  d$predictor <- stats::reorder(factor(d$predictor), d$absolute)
  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$absolute, y = .data$predictor)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = .35, colour = "grey60") +
    ggplot2::geom_col(ggplot2::aes(fill = .data$response), width = .72) +
    ggplot2::scale_fill_manual(values = .component_plot_colours, guide = "none") +
    ggplot2::labs(x = "Contribution to explained deviance", y = NULL)
  if (length(unique(d$response)) > 1L) {
    p <- p + ggplot2::facet_wrap(~response, labeller = .msgdum_component_labels())
  }
  p + .multisite_theme()
}
