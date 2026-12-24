#' Partition the variation explained by a multisite model among predictors
#'
#' Gives the variation explained by every predictor (`R2`) from one fitted
#' model, without leaving out predictors. The partition follows the variance partitioning used for joint species distribution models.
#'
#' Each predictor adds a spread and a position term to the linear predictor.
#' Its variance is calculated across the fitted combinations, using their
#' sampling weights. The share of a predictor is the variance of its summed
#' terms divided by the sum of these variances over all predictors. `R2` is
#' that share multiplied by the explained deviance of the model, so `R2` sums
#' to the explained deviance.
#'
#' For a model from [msgdum_components()], the result has one partition each for
#' total dissimilarity, its occupancy-associated part and abundance
#' heterogeneity.
#'
#' @param model An additive model fitted with [msgdum()] or
#'   [msgdum_components()], at one or several orders.
#' @param uncertainty Optional result of [msgdum_bootstrap()] for this fit. The
#'   partition is repeated for every draw, each with its own site weights,
#'   combinations, coefficients and explained deviance.
#' @returns A `msgdum_variance_partition` object with
#'   \describe{
#'   \item{`predictors`}{`R2` and `share` of each predictor. Geographic distance has a row when fitted. With
#'     `uncertainty`, `lower` and `upper` limit `R2` at the bootstrap level.}
#'   \item{`terms`}{The same partition with spread and position separated.
#'     These rows need not sum to the predictor rows when the two terms covary.}
#'   \item{`D2`}{Explained deviance of the model.}
#'   \item{`variance_ratio`}{Sum of the predictor variances divided by the
#'     variance of the full linear predictor. Values far from one show that
#'     predictor contributions covary.}
#'   \item{`draws`}{`R2` of every predictor in every converged draw.}
#'   \item{`larger`}{Share of draws in which the row predictor has a larger
#'     `R2` than the column predictor. Values near 0.5 mean that the observed
#'     sites do not separate the two.}
#'   }
#'   `draws` and `larger` are `NULL` without `uncertainty`. Use [plot()] to display it.
#'   For models at several orders, a [msgdum_orders] list of these objects.
#'
#'   For component models, `predictors` and `terms` start with a `component`
#'   column, `D2` and `variance_ratio` have one value per component, and `draws`
#'   and `larger` are lists named by component.
#' @section Component models:
#'   A partition needs an equation in which the contributions of the predictors
#'   add up. The coherent model of [msgdum_components()] has such equations for
#'   total dissimilarity and for the share due to abundance heterogeneity, but
#'   not for its occupancy-associated part, which is a product of the two.
#'   Occupancy-associated dissimilarity and abundance heterogeneity are
#'   therefore each fitted with an equation of their own, on the same
#'   combinations. `D2` belongs to these equations and can differ slightly from
#'   `summary(model)`. The `R2` values of the two parts do not add up to those
#'   of the total, because each describes the variation of its own response.
#' @section Assumptions and limitations:
#'   Like the partition it follows, covariance between predictors is not
#'   assigned to any of them. With correlated predictors the shares depend on
#'   how the model divides their joint effect. [msgdum_importance()] refits
#'   the model without each predictor and shares their joint contribution.
#'   `R2` describes the fitted combinations. It is not a test and does not
#'   measure prediction at new sites.
#'
#'   In simulated communities with two equally important predictors, `larger`
#'   was at least 0.975 or at most 0.025 in 4 to 10% of cases with 150 sites
#'   and 9 to 17% with 60 sites, at orders two, three and six. All draws agreed
#'   in at most 8%. Treat predictors as separated only at such extreme values,
#'   and require near-complete agreement with few sites. Values in between mean
#'   that the sites do not separate the predictors, not that they are equal.
#'   `R2` cannot be negative, so its interval stays above zero even for a
#'   predictor without any effect and is not evidence of an effect.
#' @references
#'   Ovaskainen, O. et al. (2017). How to make more out of community data? A
#'   conceptual framework and its implementation as models and software.
#'   *Ecology Letters* 20, 561-576. \doi{10.1111/ele.12757}.
#' @seealso [msgdum_effects()] and `plot(model, type = "gdum")` for the size and
#'   shape of effects, [msgdum_importance()]
#' @examples
#' sim <- simulate_metacommunity(35, 40, seed = 12)
#' model <- msgdum(sim$community, sim$environment, order = 3, n_sets = 500, seed = 12)
#' partition <- msgdum_variance_partition(model)
#' partition
#' plot(partition)
#' uncertainty <- msgdum_bootstrap(model, draws = 19, cores = 1)
#' msgdum_variance_partition(model, uncertainty)$larger
#'
#' # Occupancy and abundance differences, each with its own partition.
#' components <- msgdum_components(sim$community, sim$environment, order = 3, n_sets = 500, seed = 12)
#' msgdum_variance_partition(components)
#' @export
msgdum_variance_partition <- function(model, uncertainty = NULL) {
  if (inherits(model, "msgdum_orders")) {
    return(.by_order(msgdum_variance_partition, match.call(), model, parent.frame()))
  }
  if (.gdum_is_component(model)) return(.component_variance_partition(model, uncertainty))
  if (!.gdum_is_additive(model)) {
    stop("Supply an additive model fitted with msgdum() or msgdum_components().", call. = FALSE)
  }
  fit <- model$engine
  training <- model$training
  values <- .gdum_term_variances(training$design, fit, training$response,
    .model_weights(length(training$response), training$trials, sampling_weights = training$weights))
  .variance_partition(values, .gdum_term_columns(fit), fit$order,
                      .partition_draws(model, uncertainty), uncertainty)
}

# Term variances of the converged bootstrap draws.
.partition_draws <- function(model, uncertainty) {
  if (is.null(uncertainty)) return(NULL)
  result <- .gdum_bootstrap_result(model, uncertainty)
  if (is.null(result$partition)) {
    stop("Repeat msgdum_bootstrap(). These results do not contain variance partitions.", call. = FALSE)
  }
  result$partition[result$converged, , drop = FALSE]
}

# Divide the explained deviance of one equation.
.variance_partition <- function(values, columns, order, boot, uncertainty) {
  names <- names(columns$predictor)
  vars <- names(columns$position)
  R2 <- function(v) {
    total <- sum(v[names])
    if (total > 0) v[["D2"]] * v[names] / total else stats::setNames(rep(NA_real_, length(names)), names)
  }
  total <- sum(values[names])
  D2 <- values[["D2"]]
  share <- if (total > 0) unname(values[names]) / total else rep(NA_real_, length(names))
  predictors <- data.frame(predictor = names, R2 = D2 * share, share = share)
  term <- c(paste0("spread:", names), paste0("position:", vars))
  part <- unname(values[term]) / sum(values[term])
  terms <- data.frame(predictor = c(names, vars),
    term = rep(c("spread", "position"), c(length(names), length(vars))), R2 = D2 * part, share = part)
  draws <- larger <- NULL
  if (!is.null(boot)) {
    draws <- matrix(apply(boot, 1L, R2), nrow(boot), length(names), byrow = TRUE,
                    dimnames = list(NULL, names))
    tail <- (1 - uncertainty$level) / 2
    enough <- nrow(draws) >= ceiling(.95 * uncertainty$draws)
    limits <- if (enough) apply(draws, 2L, stats::quantile, probs = c(tail, 1 - tail), names = FALSE, na.rm = TRUE)
      else matrix(NA_real_, 2L, length(names))
    predictors$lower <- limits[1L, ]
    predictors$upper <- limits[2L, ]
    larger <- outer(seq_along(names), seq_along(names), Vectorize(function(i, j) {
      if (i == j) NA_real_ else mean(draws[, i] > draws[, j], na.rm = TRUE)
    }))
    dimnames(larger) <- list(names, names)
  }
  structure(list(predictors = predictors, terms = terms, D2 = D2, order = order,
                 variance_ratio = if (values[["total"]] > 0) total / values[["total"]] else NA_real_,
                 draws = draws, larger = larger, level = uncertainty$level),
            class = "msgdum_variance_partition")
}

.component_variance_partition <- function(model, uncertainty) {
  design <- model$training$design
  fits <- .component_part_fits(model)
  if (!all(vapply(fits, function(f) f$converged, NA))) {
    warning("An equation of the variance partition did not converge.", call. = FALSE)
  }
  values <- .component_term_variances(design, model$training$response, fits, model$engine, model$engine$weights)
  columns <- .gdum_term_columns(list(vars = design$vars, position = design$position, nd = 0L,
                                     has_distance = !is.null(design$geo)))
  boot <- .partition_draws(model, uncertainty)
  pick <- function(x, part) {
    prefix <- paste0(part, "|")
    names <- if (is.matrix(x)) colnames(x) else names(x)
    use <- startsWith(names, prefix)
    label <- substring(names[use], nchar(prefix) + 1L)
    if (!is.matrix(x)) return(stats::setNames(x[use], label))
    x <- x[, use, drop = FALSE]
    colnames(x) <- label
    x
  }
  parts <- lapply(stats::setNames(.component_parts, .component_parts), function(part) {
    .variance_partition(pick(values, part), columns, model$settings$order,
                        if (!is.null(boot)) pick(boot, part), uncertainty)
  })
  stack <- function(name) {
    d <- do.call(rbind, lapply(.component_parts, function(k) cbind(component = k, parts[[k]][[name]])))
    rownames(d) <- NULL
    d
  }
  get <- function(name) lapply(parts, `[[`, name)
  structure(list(predictors = stack("predictors"), terms = stack("terms"), D2 = unlist(get("D2")),
                 order = model$settings$order, variance_ratio = unlist(get("variance_ratio")),
                 draws = if (!is.null(boot)) get("draws"), larger = if (!is.null(boot)) get("larger"),
                 level = uncertainty$level), class = "msgdum_variance_partition")
}

# The equation of total dissimilarity in the coefficient layout of msgdum().
.component_total_engine <- function(model) {
  design <- model$training$design
  list(coef = drop(model$engine$transform %*% model$engine$fits$total$coef),
       nd = ncol(design$dir) + if (is.null(design$geo)) 0L else ncol(design$geo))
}

# Coefficient positions of each predictor and term.
.gdum_term_columns <- function(fit) {
  p <- length(fit$vars)
  width <- if (fit$position == "linear") 1L else 3L
  spread <- lapply(seq_len(p), function(j) 1L + 3L * (j - 1L) + seq_len(3L))
  position <- lapply(seq_len(p), function(j) 1L + fit$nd + width * (j - 1L) + seq_len(width))
  names(spread) <- names(position) <- fit$vars
  distance <- if (fit$has_distance) list(`Geographic distance` = seq.int(3L * p + 2L, fit$nd + 1L))
  list(predictor = c(Map(c, spread, position), distance), spread = c(spread, distance), position = position)
}

# Explained deviance and the variance of every fitted contribution, evaluated
# on the combinations in `design`. Compact designs are never expanded.
.gdum_term_variances <- function(design, fit, y, w, X = NULL) {
  columns <- .gdum_term_columns(fit)
  if (is.null(X) && !inherits(design, "ugdm_compact_position_design")) {
    X <- .position_layout(design, fit$has_distance)$X
  }
  link <- function(k) {
    b <- fit$coef
    b[-k] <- 0
    if (is.null(X)) .gdum_stream_predict(design, b, "link") else drop(X %*% b)
  }
  variance <- function(eta) sum(w * (eta - sum(w * eta) / sum(w))^2) / sum(w)
  each <- function(x) vapply(x, function(k) variance(link(k)), 0)
  spread <- each(columns$spread)
  position <- each(columns$position)
  names(spread) <- paste0("spread:", names(spread))
  names(position) <- paste0("position:", names(position))
  eta <- link(seq_along(fit$coef))
  null <- .binom_dev(y, rep(sum(w * y) / sum(w), length(y)), w)
  c(D2 = if (null > 0) 1 - .binom_dev(y, stats::plogis(eta), w) / null else NA_real_,
    total = variance(eta), each(columns$predictor), spread, position)
}

#' @export
print.msgdum_variance_partition <- function(x, digits = 3L, ...) {
  cat("Variation explained by each predictor, order ", x$order, "\n\n", sep = "")
  if (!is.null(x$predictors$component)) return(.print_component_partition(x, digits))
  o <- order(-x$predictors$R2)
  d <- x$predictors[o, ]
  d <- d[intersect(c("predictor", "R2", "lower", "upper", "share"), names(d))]
  d[-1L] <- lapply(d[-1L], round, digits = digits)
  print(d, row.names = FALSE)
  cat("\nExplained deviance:", round(x$D2, digits), "\n")
  if (!is.null(x$larger)) {
    cat("\nShare of ", nrow(x$draws), " bootstrap draws in which the row explains more than the column\n", sep = "")
    print(round(x$larger[o, o], 2), na.print = "")
  }
  invisible(x)
}

.print_component_partition <- function(x, digits) {
  d <- x$predictors
  number <- function(v) formatC(v, digits = digits, format = "f")
  d$text <- number(d$R2)
  if (!is.null(d$lower)) d$text <- paste0(d$text, " (", number(d$lower), "-", number(d$upper), ")")
  total <- d[d$component == "total", ]
  names <- total$predictor[order(-total$R2)]
  wide <- vapply(.component_parts, function(k) {
    part <- d[d$component == k, ]
    c(part$text[match(names, part$predictor)], number(x$D2[[k]]))
  }, character(length(names) + 1L))
  print(data.frame(predictor = c(names, "Explained deviance"), wide), row.names = FALSE)
  if (!is.null(x$draws)) {
    cat("\nParentheses give ", 100 * x$level, "% intervals over ", nrow(x$draws[[1L]]), " bootstrap draws.\n", sep = "")
  }
  invisible(x)
}

# Display names of the predictors, kept out of the stored result.
.label_partition <- function(x, labels) {
  if (is.null(labels)) return(x)
  rename <- function(v) unname(ifelse(v %in% names(labels), labels[v], v))
  x$predictors$predictor <- rename(x$predictors$predictor)
  columns <- function(m) {
    colnames(m) <- rename(colnames(m))
    m
  }
  if (!is.null(x$draws)) x$draws <- if (is.list(x$draws)) lapply(x$draws, columns) else columns(x$draws)
  x
}

.part_labels <- function(k) {
  factor(k, .component_parts, c("Total dissimilarity", "Occupancy-associated", "Abundance heterogeneity"))
}

# Variation explained by every predictor at each order.
.partition_by_order <- function(models) {
  d <- do.call(rbind, lapply(names(models), function(k) {
    x <- models[[k]]
    d <- x$predictors
    if (is.null(d$component)) d$component <- "total"
    if (is.null(d$lower)) d$lower <- d$upper <- NA_real_
    d$D2 <- if (length(x$D2) > 1L) x$D2[d$component] else x$D2
    cbind(order = as.integer(k), d[c("component", "predictor", "R2", "share", "lower", "upper", "D2")])
  }))
  first <- d[d$order == min(d$order) & d$component == "total", ]
  d$predictor <- factor(d$predictor, first$predictor[order(-first$R2)])
  d
}

.partition_orders_plot <- function(models) {
  d <- .partition_by_order(models)
  parts <- unique(d$component)
  names <- .component_labels[parts]
  limits <- d[is.finite(d$lower) & is.finite(d$upper), , drop = FALSE]
  band <- if (nrow(limits)) ggplot2::geom_ribbon(data = limits,
    ggplot2::aes(ymin = .data$lower, ymax = .data$upper, fill = .data$component), alpha = .16, colour = NA)
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$order, .data$R2, colour = .data$component)) +
    band +
    ggplot2::geom_line(linewidth = .9) + ggplot2::geom_point(size = 1.8) +
    ggplot2::facet_wrap(~predictor) +
    ggplot2::scale_x_continuous(breaks = unique(d$order)) + ggplot2::expand_limits(y = 0) +
    ggplot2::labs(x = "Zeta order", y = expression("Explained variation (" * R^2 * ")")) + .multisite_theme() +
    ggplot2::theme(strip.background = ggplot2::element_blank())
  guide <- if (length(parts) > 1L) "legend" else "none"
  p <- p + ggplot2::scale_colour_manual(values = .component_plot_colours[parts], labels = names, breaks = parts,
                                        name = NULL, guide = guide)
  if (is.null(band)) return(p)
  p + ggplot2::scale_fill_manual(values = .component_plot_colours[parts], labels = names, breaks = parts,
                                 name = NULL, guide = guide)
}

# Each column adds up to 100% of the explained deviance printed below it.
.partition_shares_plot <- function(models) {
  d <- .partition_by_order(models)
  d$predictor <- factor(d$predictor, rev(levels(d$predictor)))
  d$label <- ifelse(is.na(d$share), "", ifelse(d$share > 0 & d$share < .005, "<1",
                                               formatC(100 * d$share, digits = 0L, format = "f")))
  d$part <- .part_labels(d$component)
  d$column <- paste(d$component, d$order)
  columns <- unique(d[c("column", "order", "D2")])
  columns <- columns[order(columns$order), ]
  d$column <- factor(d$column, columns$column)
  below <- stats::setNames(paste0(columns$order, "\n", formatC(columns$D2, digits = 2L, format = "f")), columns$column)
  dark <- !is.na(d$share) & d$share > .7 * max(d$share, na.rm = TRUE)
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$column, .data$predictor, fill = 100 * .data$share)) +
    ggplot2::geom_tile(colour = "white", linewidth = .8) +
    ggplot2::geom_text(ggplot2::aes(label = .data$label), size = 3.4, colour = ifelse(dark, "white", "#263A33")) +
    ggplot2::scale_fill_gradient(low = "#EFF5F4", high = "#226866", limits = c(0, NA), na.value = "grey92",
                                 name = expression("% of explained " * R^2)) +
    ggplot2::scale_x_discrete(labels = below) +
    ggplot2::labs(x = expression("Zeta order, with the total " * R^2 * " of the model below"), y = NULL) +
    .multisite_theme() +
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                   strip.background = ggplot2::element_blank())
  if (length(unique(d$component)) > 1L) {
    p <- p + ggplot2::facet_wrap(~part, nrow = 1L, scales = "free_x")
  }
  p
}

.component_partition_plot <- function(x) {
  d <- x$predictors
  label <- .part_labels
  total <- d[d$component == "total", ]
  levels <- total$predictor[order(total$R2)]
  d$predictor <- factor(d$predictor, levels)
  d$part <- label(d$component)
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$R2, .data$predictor)) +
    ggplot2::scale_x_continuous(n.breaks = 4L) +
    ggplot2::expand_limits(x = 0) + ggplot2::facet_wrap(~part, nrow = 1L) +
    ggplot2::labs(x = expression("Explained variation (" * R^2 * ")"), y = NULL) + .multisite_theme() +
    ggplot2::theme(strip.background = ggplot2::element_blank(), panel.spacing.x = ggplot2::unit(1.4, "lines"))
  if (is.null(x$draws)) return(p + ggplot2::geom_col(fill = "#226866", width = .72))
  draws <- do.call(rbind, lapply(names(x$draws), function(k) {
    v <- x$draws[[k]]
    data.frame(part = label(k), predictor = factor(rep(colnames(v), each = nrow(v)), levels), R2 = c(v))
  }))
  .partition_marks(p, draws)
}

.partition_marks <- function(p, draws) {
  p + ggplot2::geom_violin(data = draws, fill = "#226866", colour = NA, alpha = .35, scale = "width", width = .8) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = .data$lower, xmax = .data$upper), colour = "#226866",
                            linewidth = .8, na.rm = TRUE) +
    ggplot2::geom_point(colour = "#226866", size = 2.6)
}

#' @rdname multisite-plots
#' @export
plot.msgdum_variance_partition <- function(x, ..., predictor_labels = NULL) {
  x <- .label_partition(x, predictor_labels)
  if (!is.null(x$predictors$component)) return(.component_partition_plot(x))
  d <- x$predictors
  levels <- d$predictor[order(d$R2)]
  d$predictor <- factor(d$predictor, levels)
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$R2, .data$predictor)) +
    ggplot2::expand_limits(x = 0) +
    ggplot2::labs(x = expression("Explained variation (" * R^2 * ")"), y = NULL) + .multisite_theme()
  if (is.null(x$draws)) return(p + ggplot2::geom_col(fill = "#226866", width = .72))
  draws <- data.frame(predictor = factor(rep(colnames(x$draws), each = nrow(x$draws)), levels), R2 = c(x$draws))
  .partition_marks(p, draws)
}
