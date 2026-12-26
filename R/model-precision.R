# How many combinations a model and its bootstrap need.
#
# A model fitted to m sampled combinations differs from the model fitted to all
# of them only by the noise of drawing combinations. On the scale of the linear
# predictor the squared difference is close to phi * chi^2_p / m, and the
# explained signal is phi * R2 / (1 - R2), so the squared correlation between
# both sets of predictions is 1 / (1 + chi^2_p (1 - R2) / (m R2)). Importance
# weights bounded by g inflate the variance by at most g.

.precision_coefficients <- function(predictors, position = "linear", geographic = FALSE) {
  predictors * (3 + if (position == "linear") 1 else 3) + 3 * geographic
}

.precision_sets <- function(coefficients, r2, agreement, inflation = 1, level = .95) {
  if (coefficients == 0) return(0)
  ceiling(inflation * stats::qchisq(level, coefficients) * (1 - r2) / r2 * agreement^2 / (1 - agreement^2))
}

.precision_agreement <- function(coefficients, r2, n_sets, inflation = 1, level = .95) {
  if (coefficients == 0) return(1)
  1 / sqrt(1 + inflation * stats::qchisq(level, coefficients) * (1 - r2) / (r2 * n_sets))
}

.open_fraction <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0 || x >= 1)
    stop("`", name, "` must be between zero and one.", call. = FALSE)
  invisible(x)
}

#' Number of site combinations needed to fit a model
#'
#' Calculates how many combinations a multisite model needs so that its
#' predictions agree with those of the model fitted to all combinations. No data
#' and no model are needed.
#'
#' @param predictors Number of environmental predictors.
#' @param r2 Smallest explained variation that should be modelled reliably.
#'   Models that explain less can still be fitted, but depend more on which
#'   combinations were drawn. See [msgdum_precision()].
#' @param agreement Correlation between the predictions of the model and those of
#'   the model fitted to all combinations.
#' @param position `"linear"` or `"nonlinear"` environmental position.
#' @param geographic Whether geographic distance is included.
#' @param sampling `"random"` combinations, or `"species"` for species-informed
#'   combinations, whose weights can double the sampling variance.
#' @param level Probability with which the agreement is reached.
#' @return The number of combinations.
#' @details The number is
#'   \deqn{m = g\,\chi^2_{p,level}\,\frac{1-R^2}{R^2}\,\frac{\rho^2}{1-\rho^2},}{m = g * qchisq(level, p) * (1 - R2) / R2 * rho^2 / (1 - rho^2),}
#'   where \eqn{p} is the number of coefficients besides the intercept, \eqn{\rho}
#'   is `agreement`, and \eqn{g} is one for random and two for species-informed
#'   sampling. The formula follows from the sampling variance of a regression with
#'   independently drawn rows. It treats the dispersion as constant and
#'   ignores the positive constraint on spread, which reduces the error.
#'   When `r2` is high the number can be very small. Such small samples can miss
#'   the agreement, so the representative sample of [zeta_order_information()]
#'   remains the minimum.
#'
#'   The number concerns the combinations of the observed sites. It does not show
#'   that there are enough sites, and single curves or the ranking of similar
#'   predictors need more combinations than overall predictions.
#' @seealso [zeta_order_information()], which applies it to a community, and
#'   [msgdum_precision()], which checks a fitted model.
#' @examples
#' msgdum_combinations(predictors = 3)
#' msgdum_combinations(predictors = 10, r2 = .02)
#' @export
msgdum_combinations <- function(predictors, r2 = .05, agreement = .95, position = c("linear", "nonlinear"),
                                geographic = FALSE, sampling = c("random", "species"), level = .95) {
  predictors <- .set_design_integer(predictors, "predictors")
  .open_fraction(r2, "r2")
  .open_fraction(agreement, "agreement")
  .open_fraction(level, "level")
  .coverage_flag(geographic, "geographic")
  position <- match.arg(position)
  sampling <- match.arg(sampling)
  .precision_sets(.precision_coefficients(predictors, position, geographic), r2, agreement,
                  if (sampling == "species") 2 else 1, level)
}

#' Check whether a model and its intervals have enough site combinations
#'
#' Reports how closely a fitted model is expected to agree with the model fitted
#' to all combinations and, with bootstrap results, how much wider its intervals
#' are because combinations were sampled.
#'
#' @param model A model from [msgdum()] or [msgdum_components()], for one or
#'   several orders.
#' @param uncertainty Optional result of [msgdum_bootstrap()] with `checks` of
#'   at least two.
#' @param agreement,level As in [msgdum_combinations()].
#' @param widening Accepted widening of the intervals. The default of 0.05 allows
#'   intervals that are 5% wider than with all combinations.
#' @return A data frame of class `msgdum_precision` with one row per order.
#'   `r2` is the explained deviance, corrected for the number of
#'   coefficients. `agreement` is the expected correlation with the predictions
#'   of the model fitted to all combinations, and `sets_needed` the number of
#'   combinations for the requested agreement. With `uncertainty`,
#'   `bootstrap_sets` is the number of combinations per refit, `widening` how
#'   much wider the interval of a typical effect is (0.1 is 10%), and
#'   `bootstrap_sets_needed` the number per refit for the accepted widening.
#'   The attribute `effects` has the values of every effect.
#' @details Some draws of the bootstrap are refitted with the same site weights
#'   and new combinations. Half the mean squared difference between both fits is
#'   the variance \eqn{V_c} due to drawing combinations, and the remaining
#'   variance between draws, \eqn{V_s}, is due to sites. Intervals are wider by a
#'   factor of about \eqn{\sqrt{1+V_c/V_s}}{sqrt(1 + Vc / Vs)}. \eqn{V_c} declines
#'   in proportion to the number of combinations \eqn{m}, so intervals at most
#'   \eqn{\delta}{d} wider need
#'   \deqn{m\,\frac{V_c/V_s}{(1+\delta)^2-1}}{m * (Vc / Vs) / ((1 + d)^2 - 1)}
#'   combinations per refit. The ratio is the median over position effects and
#'   the heights of spread curves. It is an estimate, which is more certain with
#'   more `checks` and `draws`. For component models, both equations are
#'   included, and the agreement refers to total dissimilarity.
#'
#'   Narrower intervals than those of all combinations require more sites.
#' @seealso [msgdum_combinations()], [msgdum_bootstrap()]
#' @examples
#' sim <- simulate_metacommunity(40, 40, seed = 12)
#' model <- msgdum(sim$community, sim$environment, order = 3, n_sets = 500, seed = 12)
#' msgdum_precision(model)
#' uncertainty <- msgdum_bootstrap(model, draws = 20, checks = 10, cores = 1)
#' msgdum_precision(model, uncertainty)
#' @export
msgdum_precision <- function(model, uncertainty = NULL, agreement = .95, widening = .05, level = .95) {
  .open_fraction(agreement, "agreement")
  .open_fraction(level, "level")
  .coverage_scalar(widening, "widening", 0)
  models <- if (inherits(model, "msgdum")) list(model) else model
  if (!is.list(models) || !length(models) ||
      !all(vapply(models, function(m) .gdum_is_additive(m) || .gdum_is_component(m), NA)))
    stop("Supply additive models fitted with msgdum() or msgdum_components().", call. = FALSE)
  effects <- list()
  out <- do.call(rbind, lapply(models, function(m) {
    k <- m$settings$order
    weights <- m$training$weights
    sets <- length(weights)
    p <- if (.gdum_is_component(m)) length(m$engine$fits$total$coef) - 1L else length(m$engine$coef) - 1L
    score <- .msgdum_scores(m$training, stats::predict(m))
    r2 <- score$D2[score$component == "total"]
    exact <- sets == round(choose(nrow(m$settings$community), k)) && all(weights == weights[1L])
    inflation <- max(weights) / mean(weights)
    if (!exact) r2 <- 1 - (1 - r2) * sets / max(sets - p, 1)
    r2 <- max(r2, 0)
    row <- data.frame(order = k, sets = sets, r2 = r2,
      agreement = if (exact) 1 else if (r2 > 0) .precision_agreement(p, r2, sets, inflation, level) else 0,
      sets_needed = if (r2 > 0) .precision_sets(p, r2, agreement, inflation, level) else Inf)
    if (!is.null(uncertainty)) {
      draw <- .gdum_bootstrap_result(m, uncertainty)
      e <- .bootstrap_widening(draw)
      ratio <- if (is.null(e)) NA_real_ else stats::median(e$ratio)
      row$bootstrap_sets <- draw$n_sets
      row$widening <- sqrt(1 + ratio) - 1
      row$bootstrap_sets_needed <- ceiling(draw$n_sets * ratio / ((1 + widening)^2 - 1))
      if (!is.null(e)) effects[[as.character(k)]] <<- cbind(order = k, e)
    }
    row
  }))
  rownames(out) <- NULL
  effects <- do.call(rbind, effects)
  if (!is.null(effects)) rownames(effects) <- NULL
  structure(out, class = c("msgdum_precision", "data.frame"), effects = effects,
            targets = c(agreement = agreement, widening = widening))
}

# Position coefficients and heights of the spread curves, by equation.
.precision_effects <- function(coefficients) {
  names <- colnames(coefficients)
  keep <- !grepl("(^|:)intercept$", names)
  spread <- grepl("_f[0-9]+$", names)
  group <- ifelse(spread, paste("spread", sub("_f[0-9]+$", "", names)), paste("position", names))[keep]
  t(rowsum(t(coefficients[, keep, drop = FALSE]), group, reorder = FALSE))
}

.bootstrap_widening <- function(draw) {
  first <- draw$coefficients
  second <- draw$repeats
  if (is.null(second)) return(NULL)
  use <- which(stats::complete.cases(second) & stats::complete.cases(first[seq_len(nrow(second)), , drop = FALSE]))
  if (length(use) < 2L) return(NULL)
  all <- .precision_effects(first[draw$converged, , drop = FALSE])
  difference <- .precision_effects(first[use, , drop = FALSE] - second[use, , drop = FALSE])
  combinations <- colMeans(difference^2) / 2
  total <- apply(all, 2L, stats::var)
  sites <- pmax(total - combinations, 0)
  keep <- total > 1e-20
  data.frame(effect = colnames(all), total_variance = total, combination_variance = combinations,
             ratio = ifelse(sites > 0, combinations / sites, Inf))[keep, ]
}

#' @export
print.msgdum_precision <- function(x, ...) {
  target <- attr(x, "targets")
  d <- as.data.frame(unclass(x)[names(x)])
  count <- function(v) ifelse(is.finite(v), format(round(v), big.mark = ",", trim = TRUE), "not estimable")
  percent <- function(v) ifelse(is.finite(v), paste0(formatC(100 * v, format = "f", digits = 1), "%"), "")
  show <- data.frame(order = d$order, combinations = count(d$sets), R2 = percent(d$r2),
                     agreement = formatC(d$agreement, format = "f", digits = 3), needed = count(d$sets_needed))
  cat("Agreement with the model fitted to all combinations (needed for ", target[["agreement"]], ")\n\n", sep = "")
  print(show, row.names = FALSE)
  if (!is.null(d$widening)) {
    cat("\nWidening of bootstrap intervals (needed per refit for ", 100 * target[["widening"]], "%)\n\n", sep = "")
    print(data.frame(order = d$order, combinations = count(d$bootstrap_sets), widening = percent(d$widening),
                     needed = count(d$bootstrap_sets_needed)), row.names = FALSE)
  }
  invisible(x)
}
