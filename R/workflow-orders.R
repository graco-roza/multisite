# Results for several zeta orders are lists named by order, of class
# `msgdum_orders`. Functions that take one model repeat their work for each.

.zeta_orders <- function(order, n, minimum = 2L) {
  if (!length(order)) stop("Supply at least one zeta order.", call. = FALSE)
  unique(vapply(order, .zeta_order_integer, integer(1L), n = n, minimum = minimum))
}

# Orders to model when none are given.
.default_orders <- function(sampling) {
  if (is.character(sampling)) return(2L)
  orders <- .zeta_plan(sampling)$recommended_orders
  if (!length(orders)) {
    stop("The sampling plan recommends no order for modelling. Choose `order` yourself.", call. = FALSE)
  }
  orders
}

.new_orders <- function(x, orders) {
  structure(stats::setNames(x, orders), class = "msgdum_orders")
}

# Repeat a call to a one-model function for every order.
.by_order <- function(f, call, models, envir) {
  args <- as.list(call)[-1L]
  args$model <- NULL
  args <- lapply(args, eval, envir)
  .new_orders(lapply(unclass(models), function(m) do.call(f, c(list(model = m), args))), names(models))
}

.order_kind <- function(x) class(x[[1L]])[1L]

#' Results at several zeta orders
#'
#' [msgdum()] and [msgdum_components()] return a `msgdum_orders` object when
#' `order` has several values. It is a list of models named by order, so
#' `models[["3"]]` is the model of order three. [msgdum_variance_partition()],
#' [msgdum_cv()] and [msgdum_importance()] accept it and return their results
#' in the same form. [msgdum_bootstrap()] and [msgdum_effects()] accept it and
#' return a single object covering all orders.
#'
#' @param object,x A `msgdum_orders` object.
#' @param i Orders to keep, as names or positions.
#' @param type Display for each order, as in the plot method of a single
#'   result (see [multisite-plots]). By default, models are compared with
#'   `"gdum"`. For a
#'   variance partition, `"predictors"` (default) shows each order separately,
#'   `"orders"` follows the variation explained by each predictor across
#'   orders, and `"shares"` is a heatmap of the percentage of the explained
#'   variation due to each predictor. Its columns add up to 100%, and the
#'   total explained variation is printed below them. `summary()` returns the
#'   numbers of all three displays, with percentages as proportions in `share`.
#' @param predictor_labels Optional named display labels for the predictors of
#'   a variance partition.
#' @param ... Further arguments for the plot method of a single result.
#' @returns `summary()` gives one data frame with an `order` column. `plot()`
#'   gives a figure covering all orders.
#' @examples
#' sim <- simulate_metacommunity(35, 40, seed = 12)
#' models <- msgdum(sim$community, sim$environment, order = 2:3, n_sets = 500, seed = 12)
#' models
#' plot(models)
#' partitions <- msgdum_variance_partition(models)
#' summary(partitions)
#' plot(partitions, type = "shares")
#' @name msgdum_orders
NULL

#' @rdname msgdum_orders
#' @export
summary.msgdum_orders <- function(object, ...) {
  pieces <- lapply(unclass(object), function(m) switch(class(m)[1L],
    msgdum = data.frame(groups = length(m$training$weights),
                        .msgdum_scores(m$training, stats::predict(m)), converged = m$engine$converged),
    msgdum_cv = m$scores, m$predictors))
  out <- do.call(rbind, Map(function(k, d) cbind(order = as.integer(k), d), names(object), pieces))
  rownames(out) <- NULL
  out
}

#' @rdname msgdum_orders
#' @export
print.msgdum_orders <- function(x, ...) {
  cat(switch(.order_kind(x), msgdum = "Multisite GDUM", msgdum_cv = "Cross-validation",
             msgdum_importance = "Contribution of each predictor to explained deviance",
             "Variation explained by each predictor"),
      ", orders ", paste(names(x), collapse = ", "), "\n\n", sep = "")
  if (.order_kind(x) == "msgdum_variance_partition" && !is.null(x[[1L]]$predictors$component)) {
    for (k in names(x)) {
      cat("Order ", k, "\n", sep = "")
      .print_component_partition(x[[k]], 3L)
      cat("\n")
    }
    return(invisible(x))
  }
  d <- if (.order_kind(x) == "msgdum_cv") {
    do.call(rbind, Map(function(k, m) cbind(order = as.integer(k), .cv_summary(m)), names(x), unclass(x)))
  } else summary(x)
  numeric <- vapply(d, is.double, NA)
  d[numeric] <- lapply(d[numeric], round, digits = 3L)
  print(d, row.names = FALSE)
  invisible(x)
}

#' @rdname msgdum_orders
#' @export
`[.msgdum_orders` <- function(x, i) {
  keep <- unclass(x)[i]
  if (!length(keep) || anyNA(names(keep))) stop("Choose orders from the fitted models.", call. = FALSE)
  .new_orders(keep, names(keep))
}

#' @rdname msgdum_orders
#' @export
plot.msgdum_orders <- function(x, type = NULL, ..., predictor_labels = NULL) {
  models <- unclass(x)
  if (.order_kind(x) == "msgdum_variance_partition") {
    type <- match.arg(type, c("predictors", "orders", "shares"))
    models <- lapply(models, .label_partition, predictor_labels)
    if (type == "orders") return(.partition_orders_plot(models))
    if (type == "shares") return(.partition_shares_plot(models))
    type <- NULL
  }
  if (.order_kind(x) == "msgdum") {
    if (is.null(type)) type <- if (identical(models[[1L]]$settings$model, "spread_only")) "observed" else "gdum"
    type <- match.arg(type, c("gdum", "effects", "observed"))
    if (type == "gdum") return(plot(models[[1L]], type = "gdum", compare = unname(models[-1L]),
                                    predictor_labels = predictor_labels, ...))
    if (type == "observed") {
      d <- do.call(rbind, lapply(models, function(m) cbind(order = m$settings$order, .msgdum_observed(m))))
      return(.msgdum_observed_plot(d, "Predictions for the fitted groups", ...))
    }
  }
  panels <- lapply(names(models), function(k) {
    p <- if (is.null(type)) plot(models[[k]], ...) else plot(models[[k]], type = type, ...)
    patchwork::wrap_elements(full = p + ggplot2::labs(title = paste("Order", k)))
  })
  # Component partitions already have a panel per part, so orders form rows.
  if (.order_kind(x) == "msgdum_variance_partition" && !is.null(models[[1L]]$predictors$component)) {
    return(patchwork::wrap_plots(panels, ncol = 1L))
  }
  patchwork::wrap_plots(panels, nrow = 1L)
}
