#' Wald tests of environmental effects
#'
#' Tests whether the spread and position effects of each predictor differ from
#' zero. Position is tested from the fitted model alone, and spread from the
#' variation among bootstrap refits.
#'
#' @param model A model from [msgdum()] or [msgdum_components()], for one or
#'   several orders.
#' @param uncertainty Optional result of [msgdum_bootstrap()] for the same model.
#'   Without it, only position is tested.
#' @return A data frame with one row per order, predictor and term. `term` is
#'   `"spread"` or `"position"`, `statistic` the Wald statistic, `df` the number
#'   of coefficients tested and `p_value` the probability of a larger statistic
#'   without an effect. Models of components also have the column `equation`.
#' @details All coefficients of one term are tested together with
#'   \deqn{W = \hat\beta^\top \hat\Sigma^{-1} \hat\beta,}{W = b' S^-1 b,}
#'   where \eqn{\hat\Sigma}{S} is the covariance of the coefficients. Combinations
#'   that share sites are not treated as independent observations, as in an
#'   ordinary Wald test.
#'
#'   For position, the covariance is calculated from the influence of each site
#'   on the fitted coefficients (see [msgdum_effects()]), and \eqn{W/df} is
#'   compared with an F distribution that accounts for the number of sites. With
#'   few sites and high orders, the test can find more effects than expected.
#'
#'   For spread, the covariance is that of the coefficients among bootstrap
#'   refits, in which sites receive random weights. This follows the
#'   \pkg{bbgdm} package.
#'
#'   Spread coefficients cannot be negative, so their p-values are approximate.
#'   Coefficients that are zero in the model and in every refit are left out of
#'   the test. A term without any other coefficient has a p-value of one. The
#'   p-value is missing when the covariance cannot be inverted.
#'
#'   A large p-value does not show that a predictor has no effect. The p-values
#'   are not adjusted for the number of tests, and the test does not compare
#'   predictors with each other.
#' @references Woolley, S. N. C., Foster, S. D., O'Hara, T. D., Wintle, B. A. and
#'   Dunstan, P. K. (2017). Characterising uncertainty in generalised
#'   dissimilarity models. *Methods in Ecology and Evolution*, 8, 985--995.
#'   \doi{10.1111/2041-210X.12710}
#' @seealso [msgdum_bootstrap()], [msgdum_effects()]
#' @examples
#' sim <- simulate_metacommunity(40, 40, seed = 12)
#' model <- msgdum(sim$community, sim$environment, order = 3, n_sets = 500, seed = 12)
#' uncertainty <- msgdum_bootstrap(model, draws = 30, cores = 1)
#' msgdum_wald(model, uncertainty)
#' msgdum_wald(model)
#' @export
msgdum_wald <- function(model, uncertainty = NULL) {
  models <- if (inherits(model, "msgdum")) list(model) else model
  if (!is.list(models) || !length(models) ||
      !all(vapply(models, function(m) .gdum_is_additive(m) || .gdum_is_component(m), NA)))
    stop("Supply additive models fitted with msgdum() or msgdum_components().", call. = FALSE)
  out <- do.call(rbind, lapply(models, function(m) {
    estimate <- .gdum_bootstrap_estimate(m)
    groups <- .wald_terms(names(estimate), names(m$settings$environment))
    position <- .position_covariance(m)
    sites <- nrow(m$settings$community)
    spread <- groups$terms$term == "spread"
    if (!is.null(uncertainty)) {
      draw <- .gdum_bootstrap_result(m, uncertainty)
      draws <- draw$coefficients[draw$converged, , drop = FALSE]
      if (nrow(draws) <= 4L) stop("Too few bootstrap refits converged. Increase `draws`.", call. = FALSE)
    }
    tests <- lapply(seq_along(spread), function(i) {
      j <- groups$columns[[i]]
      if (spread[i]) {
        if (is.null(uncertainty)) return(NULL)
        return(.wald_test(estimate[j], stats::cov(draws[, j, drop = FALSE])))
      }
      e <- groups$terms$equation[i]
      V <- position[[if (is.na(e)) "total" else e]]$covariance
      at <- sub("^[a-z]+:", "", names(estimate)[j])
      if (is.na(e)) at <- names(estimate)[j]
      .wald_test(estimate[j], V[at, at, drop = FALSE], sites)
    })
    keep <- !vapply(tests, is.null, NA)
    cbind(order = m$settings$order, groups$terms[keep, , drop = FALSE], do.call(rbind, tests[keep]))
  }))
  if (all(is.na(out$equation))) out$equation <- NULL
  rownames(out) <- NULL
  out
}

# Coefficients of every term, by equation and predictor.
.wald_terms <- function(names, predictors) {
  equation <- ifelse(grepl("^(total|share):", names), sub(":.*", "", names), NA)
  plain <- ifelse(is.na(equation), names, sub("^[a-z]+:", "", names))
  rows <- list()
  columns <- list()
  add <- function(e, predictor, term, j) {
    if (!length(j)) return()
    rows[[length(rows) + 1L]] <<- data.frame(equation = e, predictor, term)
    columns[[length(columns) + 1L]] <<- j
  }
  for (e in unique(equation)) {
    here <- if (is.na(e)) seq_along(names) else which(equation == e)
    for (v in predictors) {
      add(e, v, "spread", here[plain[here] %in% paste0(v, "_f", 1:3)])
      add(e, v, "position", here[plain[here] %in% c(v, paste0(v, c("_quadratic", "_cubic")))])
    }
    if (!"distance" %in% predictors) add(e, "distance", "spread", here[plain[here] %in% paste0("distance_f", 1:3)])
  }
  list(terms = do.call(rbind, rows), columns = columns)
}

.wald_test <- function(estimate, covariance, sites = NULL) {
  sd <- sqrt(diag(covariance))
  if (anyNA(sd)) return(data.frame(statistic = NA_real_, df = length(estimate), p_value = NA_real_))
  keep <- sd > 1e-10 | abs(estimate) > 1e-10
  df <- sum(keep)
  if (!df) return(data.frame(statistic = 0, df = 0L, p_value = 1))
  z <- estimate[keep] / sd[keep]
  # Standardised, so that coefficients close to zero do not affect inversion.
  solved <- tryCatch(solve(covariance[keep, keep, drop = FALSE] / outer(sd[keep], sd[keep]), z), error = function(e) NULL)
  if (is.null(solved)) return(data.frame(statistic = NA_real_, df = df, p_value = NA_real_))
  w <- sum(z * solved)
  p <- if (is.null(sites)) stats::pchisq(w, df, lower.tail = FALSE) else
    stats::pf(w / df, df, sites - df, lower.tail = FALSE)
  data.frame(statistic = w, df = df, p_value = p)
}
