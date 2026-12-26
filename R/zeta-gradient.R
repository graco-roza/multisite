#' Follow composition as sites become more different
#'
#' Shows how occupancy-associated dissimilarity and abundance heterogeneity
#' change as the sites of a group become environmentally more different. Under
#' niche differences, populations are expected to change in abundance between
#' similar sites, and taxa to be lost and replaced between very different sites.
#' Abundance heterogeneity then makes up less of the dissimilarity as the
#' environmental difference grows. No model is fitted.
#'
#' Random groups of many sites are rarely similar. Half of the groups are
#' therefore drawn from the nearest neighbours of a site, so that every order
#' covers small and large differences. When `n_sets` allows every pair, order
#' two uses them all. Predictors are standardised, and the difference of a
#' group is the mean Euclidean distance between its sites.
#' @inheritParams msgdum
#' @param order One or more group sizes (default two and three).
#' @param predictors Names of the predictors to show separately. By default,
#'   all predictors are combined in one environmental difference.
#' @param n_sets Number of groups per order and predictor (default 20000).
#' @param bins Number of equal steps of environmental difference (default 8).
#'   Steps with fewer than 30 groups are omitted.
#' @param level Confidence level of the intervals (default 0.90).
#' @returns A table with one row per order, predictor, step and component:
#'   the mean environmental difference (`difference`), the numbers of groups
#'   (`n_groups`) and of distinct sites (`n_sites`), and the mean (`estimate`)
#'   with its interval (`lower`, `upper`). Components are shared composition,
#'   occupancy and abundance heterogeneity, which sum to one, and
#'   `heterogeneity_share`, the part of total dissimilarity due to abundance
#'   heterogeneity. Use [plot()] to draw the components or, with
#'   `type = "share"`, that part.
#' @section Assumptions and limitations:
#'   The result describes the observed sites. Each predictor is taken on its
#'   own, so a trend can be due to a correlated predictor. Use
#'   [msgdum_components()] to separate predictors. Intervals show the
#'   uncertainty from the choice of sites, by linearising the Bayesian
#'   bootstrap of sites within each step.
#' @seealso [zeta_partition()], [msgdum_components()]
#' @examples
#' data(epa_lakes)
#' nutrients <- log10(epa_lakes$environment[c("TP", "TN", "Chla")])
#' gradient <- zeta_gradient(epa_lakes$community, nutrients, order = c(2, 6),
#'                           n_sets = 2000, seed = 1)
#' plot(gradient)
#' @export
zeta_gradient <- function(community, environment, order = 2:3, predictors = NULL,
                          n_sets = 20000L, bins = 8L, level = .90, seed = NULL) {
  x <- .msgdum_input(community, environment, NULL, FALSE, FALSE, order, "random", n_sets, NULL, 0)
  bins <- .set_design_integer(bins, "bins", minimum = 2L)
  if (length(level) != 1L || !is.numeric(level) || !is.finite(level) || level <= 0 || level >= 1) {
    stop("`level` must be between 0 and 1.", call. = FALSE)
  }
  if (!is.null(predictors) && (!length(predictors) || anyDuplicated(predictors) ||
      !all(predictors %in% names(x$environment)))) {
    stop("`predictors` must be distinct names of columns in `environment`.", call. = FALSE)
  }
  varies <- vapply(x$environment, function(z) stats::sd(z) > 0, logical(1L))
  if (!all(varies[if (is.null(predictors)) names(varies) else predictors])) {
    stop("Every predictor must vary among sites.", call. = FALSE)
  }
  z <- scale(as.matrix(x$environment))
  q <- .conditional_community(x$community, relative = TRUE)
  sets <- if (is.null(predictors)) list("All predictors" = colnames(z)) else
    stats::setNames(as.list(predictors), predictors)
  run <- function() do.call(rbind, lapply(x$order, function(k) {
    do.call(rbind, lapply(names(sets), function(v) {
      cbind(order = k, predictor = v,
            .gradient_bins(q, z[, sets[[v]], drop = FALSE], k, x$n_sets, bins, level))
    }))
  }))
  out <- if (is.null(seed)) run() else withr::with_seed(seed, run())
  out$predictor <- factor(out$predictor, names(sets))
  rownames(out) <- NULL
  structure(out, class = c("zeta_gradient", class(out)), level = level)
}

.gradient_sets <- function(z, k, n_sets) {
  n <- nrow(z)
  if (k == 2L && choose(n, 2) <= n_sets) return(sample_sets(n, 2L, n_sets))
  near <- floor(n_sets / 2)
  idx <- matrix(0L, near, k)
  pool <- pmin(n, pmax(k, round(exp(stats::runif(near, log(k), log(n))))))
  focal <- sample.int(n, near, replace = TRUE)
  tz <- t(z)
  for (rows in split(seq_len(near), focal)) {
    # Random order among ties, so that repeated values do not favour a site.
    ranked <- order(colSums((tz - tz[, focal[rows[1L]]])^2), stats::runif(n))
    for (j in rows) idx[j, ] <- ranked[sample.int(pool[j], k)]
  }
  rbind(idx, t(vapply(seq_len(n_sets - near), function(j) sample.int(n, k), integer(k))))
}

.gradient_difference <- function(z, idx) {
  pairs <- utils::combn(ncol(idx), 2L)
  total <- numeric(nrow(idx))
  for (j in seq_len(ncol(pairs))) {
    total <- total + sqrt(rowSums((z[idx[, pairs[1L, j]], , drop = FALSE] -
                                   z[idx[, pairs[2L, j]], , drop = FALSE])^2))
  }
  total / ncol(pairs)
}

.gradient_bins <- function(q, z, k, n_sets, bins, level) {
  idx <- .gradient_sets(z, k, n_sets)
  storage.mode(idx) <- "integer"
  difference <- .gradient_difference(z, idx)
  parts <- .relative_partition(q, idx)
  # The most extreme one per cent of the groups would stretch the steps.
  range <- c(min(difference), stats::quantile(difference, .99, names = FALSE))
  if (range[2L] <= range[1L]) stop("Sites do not differ enough to form steps.", call. = FALSE)
  step <- pmin(bins, 1L + floor(bins * (difference - range[1L]) / diff(range)))
  critical <- stats::qnorm(1 - (1 - level) / 2)
  rows <- split(seq_along(step), step)
  rows <- rows[lengths(rows) >= 30L]
  if (!length(rows)) stop("No step has 30 groups. Increase `n_sets` or use fewer `bins`.", call. = FALSE)
  do.call(rbind, lapply(rows, function(i) {
    m <- colMeans(parts[i, c("C", "O", "H"), drop = FALSE])
    total <- m[["O"]] + m[["H"]]
    share <- if (total > 0) m[["H"]] / total else NA_real_
    deviation <- sweep(parts[i, c("C", "O", "H"), drop = FALSE], 2L, m)
    deviation <- cbind(deviation, if (total > 0)
      ((1 - share) * parts[i, "H"] - share * parts[i, "O"]) / total else NA_real_)
    influence <- rowsum(deviation[rep(seq_along(i), k), , drop = FALSE], as.vector(idx[i, , drop = FALSE]))
    se <- sqrt(colSums((influence / length(i))^2))
    estimate <- c(m, share)
    data.frame(difference = mean(difference[i]), n_groups = length(i), n_sites = nrow(influence),
      component = c("shared", "occupancy", "heterogeneity", "heterogeneity_share"),
      estimate = unname(estimate), lower = unname(pmax(0, estimate - critical * se)),
      upper = unname(pmin(1, estimate + critical * se)))
  }))
}

#' @rdname multisite-plots
#' @export
plot.zeta_gradient <- function(x, type = c("components", "share"), ..., predictor_labels = NULL) {
  type <- match.arg(type)
  keep <- if (type == "components") c("occupancy", "heterogeneity") else "heterogeneity_share"
  d <- as.data.frame(x)[x$component %in% keep & is.finite(x$estimate), , drop = FALSE]
  if (!is.null(predictor_labels)) {
    known <- levels(d$predictor) %in% names(predictor_labels)
    levels(d$predictor)[known] <- unname(predictor_labels[levels(d$predictor)[known]])
  }
  d$order <- factor(paste("Order", d$order), paste("Order", sort(unique(d$order))))
  d$component <- factor(d$component, keep)
  colours <- c(.component_plot_colours[c("occupancy", "heterogeneity")],
               heterogeneity_share = .component_plot_colours[["heterogeneity"]])[keep]
  panels <- unique(d[c("order", "predictor")])
  panels <- panels[order(panels$order, panels$predictor), ]
  panels$letter <- .panel_letters(nrow(panels))
  facets <- c(nlevels(d$order), nlevels(d$predictor)) > 1L
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$difference, .data$estimate, colour = .data$component)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper, fill = .data$component),
                         alpha = .2, colour = NA) +
    ggplot2::geom_line(linewidth = .8) + ggplot2::geom_point(size = 1.8) +
    ggplot2::scale_colour_manual(values = colours, labels = .component_labels, aesthetics = c("colour", "fill")) +
    ggplot2::scale_y_continuous(labels = scales::label_percent(), breaks = seq(0, 1, .25)) +
    ggplot2::coord_cartesian(ylim = c(0, if (any(facets)) 1.12 else 1)) +
    ggplot2::labs(x = "Environmental difference between sites (standard deviations)",
      y = if (type == "share") "Dissimilarity due to abundance heterogeneity" else "Proportion of composition",
      colour = NULL, fill = NULL) + .multisite_theme()
  if (type == "share") p <- p + ggplot2::theme(legend.position = "none")
  if (any(facets)) {
    p <- p + ggplot2::geom_text(data = panels, ggplot2::aes(x = -Inf, y = Inf, label = .data$letter),
                                inherit.aes = FALSE, fontface = "bold", hjust = -.6, vjust = 1.3) +
      ggplot2::theme(strip.background = ggplot2::element_blank())
    p <- p + if (all(facets)) ggplot2::facet_grid(order ~ predictor, scales = "free_x") else
      ggplot2::facet_wrap(if (facets[1L]) "order" else "predictor", scales = "free_x")
  }
  p
}

.panel_letters <- function(n) {
  if (n <= 26L) LETTERS[seq_len(n)] else paste0(rep(LETTERS, each = 26L), LETTERS)[seq_len(n)]
}
