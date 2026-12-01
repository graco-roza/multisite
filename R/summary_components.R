#' Print a fitted component MS-GDUM
#'
#' A short header: model, architecture, order, number of site sets,
#' predictors and convergence. Use [summary()] for the fit and the effect
#' sizes and [ugdm_plot_components()] for the plot.
#' @param x A `ugdm_component_fit` from [ugdm_fit_components()].
#' @param ... Unused.
#' @return `x`, invisibly.
#' @seealso [summary.ugdm_component_fit()], [ugdm_plot_components()]
#' @export
print.ugdm_component_fit <- function(x, ...) {
  geo <- !is.null(x$reference$dist_basis)
  cat("Component MS-GDUM fit\n")
  cat("  model: ", x$model, ", architecture: ", x$architecture, ", zeta order: ", x$order, "\n", sep = "")
  cat("  site sets: ", nrow(x$sets), "; predictors: ", paste(x$vars, collapse = ", "),
      if (geo) "; geographic distance" else "", "\n", sep = "")
  cat("  converged: ", if (isTRUE(x$converged)) "yes" else "NO", "\n", sep = "")
  cat("Use summary() for fit and effect sizes, plot() for spread and position.\n")
  invisible(x)
}

#' Summarise a fitted component MS-GDUM
#'
#' Collects what a user needs to read a fit: its set-up, the deviance explained
#' by each fitted part, and one row per predictor with the **spread** effect
#' (the maximum of the GDM-style partial-ecological-distance curve, the sum of
#' its I-spline coefficients) and the **position** effect (change in the linear
#' predictor for sites `contrast` standard deviations above and below the
#' reference mean). Effects are on the link scale; see
#' [ugdm_component_effects()].
#'
#' When the fit has Bayesian-bootstrap draws (`ugdm_fit_components(...,
#' bootstrap = B)`, or `draws` supplied) the effect table also reports the
#' median and the lower and upper limits over the draws, and the header reports
#' the effective number of sets and convergence of the draws.
#'
#' @param object A `ugdm_component_fit` from [ugdm_fit_components()].
#' @param draws Refits of the same design; `NULL` uses `object$draws` when present, `FALSE` ignores them.
#' @param component Fitted part to summarise; see [ugdm_component_effects()].
#' @param contrast Distance of the high and low position from the reference
#'   mean, in standard deviations.
#' @param level Coverage of the interval over `draws`.
#' @param ... Unused.
#' @return An object of class `summary.ugdm_component_fit` with elements
#'   `setup`, `deviance` (one row per fitted part: `part`, `deviance`,
#'   `null_deviance`, `explained`) and `effects` (one row per predictor).
#'   `effects` has columns `predictor`, `spread` and, if the model has position
#'   terms, `position_low` and `position_high`; with `draws` each of these is
#'   followed by `_lower` and `_upper` limits and holds the draw medians.
#' @examples
#' set.seed(1)
#' n <- 40
#' env <- data.frame(phosphorus = rnorm(n), water = rnorm(n))
#' x <- cbind(1, matrix(rpois(n * 9, 1), n))
#' sets <- sample_sets(n, 3, 300)
#' fit <- ugdm_fit_components(ugdm_component_design(env, sets), ugdm_component_response(x, sets))
#' fit
#' summary(fit)
#' @seealso [print.ugdm_component_fit()], [ugdm_component_effects()]
#' @export
summary.ugdm_component_fit <- function(object, draws = NULL, component = "total", contrast = 1, level = .95, ...) {
  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1) stop("`level` must be between 0 and 1.")
  eff <- ugdm_component_effects(object, draws = draws, component = component, contrast = contrast,
                                distance = !is.null(object$reference$dist_basis))
  w <- object$weights
  setup <- list(model = object$model, architecture = object$architecture, order = object$order,
    n_sets = nrow(object$sets), effective_sets = if (length(w)) sum(w)^2 / sum(w^2) else nrow(object$sets),
    predictors = object$vars, geography = !is.null(object$reference$dist_basis),
    converged = isTRUE(object$converged), n_draws = eff$n_draws, component = component,
    boot = if (eff$n_draws > 0L && !is.null(object$bootstrap) && identical(length(object$draws), eff$n_draws)) {
      list(converged = sum(object$bootstrap$converged), ess_fraction = stats::median(object$bootstrap$ess) / nrow(object$sets))
    })
  parts <- names(object$fits)
  dev <- do.call(rbind, lapply(parts, function(p) {
    f <- object$fits[[p]]
    nd <- if (is.null(f$null_deviance)) NA_real_ else f$null_deviance
    d <- if (is.null(f$deviance)) NA_real_ else f$deviance
    data.frame(part = p, deviance = d, null_deviance = nd,
               explained = if (is.finite(nd) && nd > 0) 1 - d / nd else NA_real_, stringsAsFactors = FALSE)
  }))
  s <- eff$spread[!duplicated(eff$spread[c("draw", "predictor")]), c("draw", "predictor", "total")]
  names(s)[3L] <- "spread"
  long <- list(spread = s)
  if (!is.null(eff$position)) {
    p <- eff$position
    long$position_low <- data.frame(draw = p$draw[p$position == "low"], predictor = p$predictor[p$position == "low"],
                                   position_low = p$value[p$position == "low"], stringsAsFactors = FALSE)
    long$position_high <- data.frame(draw = p$draw[p$position == "high"], predictor = p$predictor[p$position == "high"],
                                    position_high = p$value[p$position == "high"], stringsAsFactors = FALSE)
  }
  vars <- c(object$vars, if (setup$geography) "geographic_distance")
  a <- (1 - level) / 2
  cell <- function(tab, nm) {
    v <- tab[[nm]]; id <- tab$predictor
    res <- lapply(vars, function(u) {
      z <- v[id == u & tab$draw > 0L]
      z0 <- v[id == u & tab$draw == 0L]
      if (!length(z)) return(c(est = if (length(z0)) z0 else NA_real_, lower = NA_real_, upper = NA_real_))
      c(est = stats::median(z), lower = stats::quantile(z, a, names = FALSE), upper = stats::quantile(z, 1 - a, names = FALSE))
    })
    out <- as.data.frame(do.call(rbind, res)); names(out) <- if (eff$n_draws > 0L) c(nm, paste0(nm, "_lower"), paste0(nm, "_upper")) else c(nm, "l", "u")
    if (eff$n_draws == 0L) out <- out[nm]
    out
  }
  effects <- data.frame(predictor = vars, stringsAsFactors = FALSE)
  for (nm in names(long)) {
    cc <- cell(long[[nm]], nm)
    effects <- cbind(effects, cc)
  }
  if (!is.null(eff$position) && setup$geography) { effects$position_low[effects$predictor == "geographic_distance"] <- NA; effects$position_high[effects$predictor == "geographic_distance"] <- NA }
  rownames(effects) <- NULL
  structure(list(setup = setup, deviance = dev, effects = effects, level = level, contrast = contrast),
            class = "summary.ugdm_component_fit")
}

#' @rdname summary.ugdm_component_fit
#' @param x A `summary.ugdm_component_fit` object.
#' @param digits Significant digits shown.
#' @export
print.summary.ugdm_component_fit <- function(x, digits = 3L, ...) {
  s <- x$setup
  cat("Component MS-GDUM: ", s$model, " model, ", s$architecture, " architecture, zeta order ", s$order, "\n", sep = "")
  cat(s$n_sets, " site sets",
      if (abs(s$effective_sets - s$n_sets) > 1e-8) sprintf(" (effective %.0f under the fit weights)", s$effective_sets) else "",
      "; converged: ", if (s$converged) "yes" else "NO", "\n", sep = "")
  cat("\nDeviance explained by each fitted part\n")
  d <- x$deviance; d$explained <- round(d$explained, digits); d$deviance <- signif(d$deviance, digits); d$null_deviance <- signif(d$null_deviance, digits)
  print(d, row.names = FALSE)
  cat("\nEffects on the link scale (", s$component, ")\n", sep = "")
  cat("  spread: maximum of the partial-ecological-distance curve (>= 0 for the total)\n")
  if ("position_low" %in% names(x$effects)) {
    cat("  position: change for sites ", x$contrast, " SD below / above the reference mean\n", sep = "")
  }
  if (s$n_draws > 0L) cat("  median and ", format(100 * x$level), "% interval over ", s$n_draws, " draws\n", sep = "")
  if (!is.null(s$boot)) cat(sprintf("  draws: %d of %d converged; median effective sets %.0f%% of the sets\n", s$boot$converged, s$n_draws, 100 * s$boot$ess_fraction))
  e <- x$effects
  if (s$n_draws > 0L) {
    show <- data.frame(predictor = e$predictor, stringsAsFactors = FALSE)
    f <- function(v) formatC(v, digits = digits, format = "g")
    for (nm in intersect(c("spread", "position_low", "position_high"), names(e))) {
      show[[nm]] <- ifelse(is.na(e[[nm]]), "NA", paste0(f(e[[nm]]), " [", f(e[[paste0(nm, "_lower")]]), ", ", f(e[[paste0(nm, "_upper")]]), "]"))
    }
    e <- show
  } else {
    num <- vapply(e, is.numeric, logical(1L)); e[num] <- lapply(e[num], signif, digits = digits)
  }
  print(e, row.names = FALSE)
  invisible(x)
}
