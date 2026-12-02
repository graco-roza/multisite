#' Spread and position effects of a component MS-GDUM
#'
#' Extracts, in tidy form, the two kinds of effect that a fitted component
#' MS-GDUM attaches to every predictor, on the link (logit) scale.
#'
#' * **Spread** is the GDM-style partial ecological distance. The directional
#'   columns of the design are \eqn{|I_k(x_1) - I_k(x_2)|} of I-splines of the
#'   site value, so a predictor's spread effect is
#'   \eqn{f(z) = \sum_k \beta_k I_k(z)}, a function of the standardised value
#'   \eqn{z} that starts at 0 at the lowest value and reaches its maximum,
#'   \eqn{\sum_k \beta_k}, at the highest. The coefficients of the total
#'   dissimilarity are constrained to be non-negative by default
#'   (`monotone_total = TRUE` in [ugdm_fit_components()]), so that curve cannot
#'   decrease. Other model parts (for example the heterogeneity share) are
#'   unconstrained and their curves may be negative.
#' * **Position** is the signed, non-directional effect of where a set of sites
#'   sits along the gradient. It is reported as the change in the linear
#'   predictor of a pair of identical sites (zero spread) located `contrast`
#'   standard deviations above or below the reference mean, relative to a pair
#'   at the reference mean, with all other predictors and geographic distance
#'   held at the reference.
#'
#' @param fit A fitted `ugdm_component_fit` with model `"additive"` or
#'   `"spread_only"` (`"spread_only"` has no position terms).
#' @param draws Refits of the same design, normally the Bayesian-bootstrap draws
#'   kept by `ugdm_fit_components(..., bootstrap = B)`. `NULL` (default) uses
#'   `fit$draws` when the fit has them; `FALSE` ignores them; a list of fits
#'   supplies your own. Effects are returned for each draw as well as for `fit`.
#' @param component Which fitted part to extract. For the default coherent
#'   architecture these are `"total"` (default) and `"share"`, the heterogeneity
#'   share of the total; for the independent architecture they are `"total"`,
#'   `"occupancy"` and `"heterogeneity"`.
#' @param predictors Optional character vector of predictors to keep.
#' @param n Number of points per spread curve.
#' @param contrast Distance, in standard deviations of the training scale, of
#'   the high and low position from the reference mean.
#' @param distance Also return the spread effect of geographic distance
#'   (a function of kilometres or coordinate units) when the model has one.
#' @return An object of class `ugdm_component_effects`: a list with data frames
#'   `spread` (columns `draw`, `predictor`, `x`, `value`, `total`, where `total`
#'   is the curve maximum \eqn{\sum_k \beta_k}) and `position` (columns `draw`,
#'   `predictor`, `position`, `value`). `draw` is 0 for `fit` and 1, 2, ... for
#'   `draws`.
#' @seealso [ugdm_plot_components()]
#' @export
ugdm_component_effects <- function(fit, draws = NULL, component = "total",
    predictors = NULL, n = 100L, contrast = 1, distance = FALSE) {
  .effect_check_fit(fit)
  if (isFALSE(draws)) draws <- NULL else if (is.null(draws)) draws <- fit$draws
  if (!length(draws)) draws <- NULL
  if (!is.null(draws)) {
    if (!is.list(draws) || inherits(draws, "ugdm_component_fit") || !length(draws)) {
      stop("`draws` must be a list of fitted component models.")
    }
    for (d in draws) .effect_check_fit(d, fit)
  }
  if (!is.numeric(contrast) || length(contrast) != 1L || !is.finite(contrast) || contrast <= 0) {
    stop("`contrast` must be one positive number.")
  }
  if (!is.numeric(n) || length(n) != 1L || n < 2) stop("`n` must be at least 2.")
  if (!component %in% names(fit$fits)) {
    stop("`component` must be one of: ", paste(names(fit$fits), collapse = ", "), ".")
  }
  vars <- fit$vars
  if (!is.null(predictors)) {
    if (!all(predictors %in% vars)) stop("Unknown predictor: ", paste(setdiff(predictors, vars), collapse = ", "))
    vars <- predictors
  }
  all_fits <- c(list(fit), draws)
  syn <- .effect_position_design(fit, contrast)
  parts <- lapply(seq_along(all_fits), function(i) {
    f <- all_fits[[i]]
    list(spread = .effect_spread(f, component, vars, as.integer(n), distance, i - 1L),
         position = if (!is.null(syn)) .effect_position(f, component, vars, syn, i - 1L))
  })
  out <- list(spread = do.call(rbind, lapply(parts, `[[`, "spread")),
              position = if (!is.null(syn)) do.call(rbind, lapply(parts, `[[`, "position")),
              component = component, contrast = contrast, n_draws = length(draws),
              model = fit$model)
  rownames(out$spread) <- NULL
  if (!is.null(out$position)) rownames(out$position) <- NULL
  class(out) <- "ugdm_component_effects"
  out
}

.effect_check_fit <- function(fit, reference = NULL) {
  if (!inherits(fit, "ugdm_component_fit")) stop("Supply a fitted component model from ugdm_fit_components().")
  if (fit$model == "interaction") {
    stop("Spread and position effects are not separable in the interaction model; fit `additive` or `spread_only`.")
  }
  if (!is.null(reference) && (!identical(fit$vars, reference$vars) || !identical(fit$model, reference$model) ||
      !identical(fit$reference, reference$reference))) {
    stop("Every draw must come from the same design as `fit`.")
  }
  invisible(TRUE)
}

# column positions of the full layout that `fit$transform` maps from
.effect_layout <- function(fit) {
  p <- nrow(fit$transform)
  ngeo <- if (is.null(fit$reference$dist_basis)) 0L else ncol(fit$reference$dist_basis)
  npos <- 3L * length(fit$vars)   # the layout always carries position columns; spread_only drops them through `keep`
  nd <- p - 1L - npos
  stopifnot(nd == 3L * length(fit$vars) + ngeo)
  list(spread = lapply(seq_along(fit$vars), function(j) 1L + 3L * (j - 1L) + 1:3),
       geo = if (ngeo) 1L + 3L * length(fit$vars) + seq_len(ngeo))
}

.effect_beta <- function(fit, component) {
  fi <- fit$fits[[component]]
  if (isTRUE(is.finite(fi$constant_value))) return(rep(0, nrow(fit$transform)))
  drop(fit$transform %*% fi$coef)
}

.effect_spread <- function(fit, component, vars, n, distance, draw) {
  b <- .effect_beta(fit, component); lay <- .effect_layout(fit)
  eb <- fit$reference$environment_basis
  one <- function(j) {
    sp <- eb$splines[[j]]
    bk <- attr(sp, "Boundary.knots")
    z <- seq(bk[1L], bk[2L], length.out = n)
    I <- suppressWarnings(stats::predict(sp, newx = z))
    cols <- lay$spread[[j]]
    data.frame(draw = draw, predictor = fit$vars[j], x = z, value = drop(I %*% b[cols]),
               total = sum(b[cols]), stringsAsFactors = FALSE)
  }
  out <- lapply(match(vars, fit$vars), one)
  if (distance && !is.null(lay$geo)) {
    r <- fit$reference$dist_range
    d <- seq(r[1L], r[2L], length.out = n)
    I <- suppressWarnings(stats::predict(fit$reference$dist_basis, newx = (d - r[1L]) / (r[2L] - r[1L])))
    out[[length(out) + 1L]] <- data.frame(draw = draw, predictor = "geographic_distance", x = d,
      value = drop(I %*% b[lay$geo]), total = sum(b[lay$geo]), stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}

# one set per scenario made of `order` copies of the same site, so spread is zero and geography is at zero distance
.effect_position_design <- function(fit, contrast) {
  if (fit$model == "spread_only") return(NULL)
  eb <- fit$reference$environment_basis
  vars <- fit$vars; P <- length(vars)
  centre <- eb$center[vars]; scale <- eb$scale[vars]
  scen <- list(list(j = 0L, pos = "reference", z = 0))
  for (j in seq_len(P)) {
    scen[[length(scen) + 1L]] <- list(j = j, pos = "low", z = -contrast)
    scen[[length(scen) + 1L]] <- list(j = j, pos = "high", z = contrast)
  }
  rows <- lapply(scen, function(s) {
    v <- centre
    if (s$j > 0L) v[s$j] <- centre[s$j] + s$z * scale[s$j]
    matrix(v, nrow = fit$order, ncol = P, byrow = TRUE)
  })
  env <- as.data.frame(do.call(rbind, rows)); names(env) <- vars
  m <- length(scen)
  sets <- matrix(seq_len(m * fit$order), m, fit$order, byrow = TRUE); storage.mode(sets) <- "integer"
  coords <- if (!is.null(fit$reference$dist_basis)) {
    # identical coordinates within a set; sets are placed apart so the distance matrix is well formed
    cbind(rep(seq_len(m), each = fit$order) * 1e-3, 0)
  }
  design <- ugdm_component_design(env, sets, fit$model, coordinates = coords, reference = fit, lonlat = FALSE,
                                  coordinate_position = FALSE)
  list(design = design, scen = data.frame(
    predictor = vapply(scen, function(s) if (s$j > 0L) vars[s$j] else NA_character_, ""),
    position = vapply(scen, `[[`, "", "pos"), stringsAsFactors = FALSE))
}

.effect_position <- function(fit, component, vars, syn, draw) {
  eta <- drop(.component_prediction_matrix(fit, syn$design) %*% fit$fits[[component]]$coef)
  if (isTRUE(is.finite(fit$fits[[component]]$constant_value))) eta <- rep(0, length(eta))
  base <- eta[syn$scen$position == "reference"]
  keep <- syn$scen$position != "reference" & syn$scen$predictor %in% vars
  data.frame(draw = draw, predictor = syn$scen$predictor[keep], position = syn$scen$position[keep],
             value = eta[keep] - base, stringsAsFactors = FALSE)
}

#' Print the spread and position effects of a component fit
#' @param x A `ugdm_component_effects` object.
#' @param ... Unused.
#' @return `x`, invisibly.
#' @export
print.ugdm_component_effects <- function(x, ...) {
  cat("Spread and position effects (", x$component, ", link scale), ", x$n_draws, " draw(s)\n", sep = "")
  mx <- x$spread[x$spread$draw == 0L, c("predictor", "total")]
  mx <- mx[!duplicated(mx$predictor), ]
  cat("Spread: maximum of each curve (sum of I-spline coefficients)\n")
  print(stats::setNames(round(mx$total, 3), mx$predictor))
  if (!is.null(x$position)) {
    cat("Position: +/-", x$contrast, " SD from the reference mean\n", sep = "")
    p <- x$position[x$position$draw == 0L, ]
    print(stats::setNames(round(p$value, 3), paste(p$predictor, p$position)))
  }
  invisible(x)
}

#' Plot the spread and position effects of a component MS-GDUM
#'
#' Draws the two effect types of [ugdm_component_effects()] side by side:
#' **spread** as GDM-style partial-ecological-distance curves (left) and
#' **position** as a forest plot of point estimates with intervals (right).
#' Either panel can be drawn alone.
#'
#' When the fit has Bayesian-bootstrap draws (`ugdm_fit_components(...,
#' bootstrap = B)`, or `draws` supplied), curves and points show the median over
#' the draws and the forest plot adds the intervals in `width`. Without draws the
#' full-data fit is shown with no intervals. The plot is in base graphics; the data used are
#' returned invisibly so that other graphics packages can redraw them.
#'
#' @inheritParams ugdm_component_effects
#' @param which `"both"` (default) for spread and position side by side,
#'   `"spread"` or `"position"` for one of them. A model without position terms
#'   (`"spread_only"`) always draws the spread panel only.
#' @param width Interval widths for the position forest, widest last. The
#'   thick bar is the first, the thin bar the last.
#' @param colors Colours for the predictors, recycled; the same predictor keeps
#'   the same colour in both panels.
#' @param labels Optional named character vector of display names for the
#'   predictors.
#' @param layout If `TRUE` (default) the function sets the plot layout itself;
#'   use `FALSE` to draw into a layout of your own.
#' @param ... Further graphical parameters passed to the spread curves
#'   (`lwd`, `lty`).
#' @return The `ugdm_component_effects` data, invisibly.
#' @examples
#' set.seed(1)
#' n <- 40
#' env <- data.frame(phosphorus = rnorm(n), water = rnorm(n))
#' x <- cbind(1, matrix(rpois(n * 9, 1), n))
#' sets <- sample_sets(n, 3, 300)
#' design <- ugdm_component_design(env, sets)
#' fit <- ugdm_fit_components(design, ugdm_component_response(x, sets))
#' ugdm_plot_components(fit)
#' ugdm_plot_components(fit, which = "spread")
#' @seealso [ugdm_component_effects()]
#' @export
ugdm_plot_components <- function(fit, which = c("both", "spread", "position"), draws = NULL,
    component = "total", predictors = NULL, contrast = 1, width = c(.66, .95), colors = NULL,
    labels = NULL, layout = TRUE, distance = FALSE, ...) {
  which <- match.arg(which)
  if (!is.numeric(width) || length(width) < 1L || any(width <= 0 | width >= 1)) {
    stop("`width` must hold interval probabilities strictly between 0 and 1.")
  }
  eff <- if (inherits(fit, "ugdm_component_effects")) fit else
    ugdm_component_effects(fit, draws, component, predictors, contrast = contrast, distance = distance)
  has_pos <- !is.null(eff$position)
  if (which == "position" && !has_pos) stop("This model has no position terms (`spread_only`).")
  panels <- if (which == "both") c("spread", if (has_pos) "position") else which
  if (distance && "spread" %in% panels && any(eff$spread$predictor == "geographic_distance")) panels <- c(panels, "distance")
  vars <- unique(eff$spread$predictor[eff$spread$predictor != "geographic_distance"])
  pal <- if (is.null(colors)) c("#226B8A", "#9A4D24", "#58734D", "#75568B", "#505050", "#B58B00", "#8A2D5B") else colors
  col <- stats::setNames(rep_len(pal, length(vars) + 1L), c(vars, "geographic_distance"))
  nm <- function(v) { out <- v; i <- v %in% names(labels); out[i] <- labels[v[i]]; out }
  if (layout) {
    old <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old))
    if (length(panels) > 1L) graphics::layout(matrix(seq_along(panels), 1L), widths = c(1.45, 1, .8)[seq_along(panels)])
  }
  if ("spread" %in% panels) .draw_spread(eff, col, nm, ...)
  if ("position" %in% panels) .draw_position(eff, col, nm, width)
  if ("distance" %in% panels) .draw_distance(eff, col)
  invisible(eff)
}

#' @rdname ugdm_plot_components
#' @param x A fitted `ugdm_component_fit`.
#' @export
plot.ugdm_component_fit <- function(x, ...) {
  ugdm_plot_components(x, ...)
}

# median across draws when there are draws, otherwise the full-data fit
.effect_centre <- function(d, by, value = "value") {
  d <- if (any(d$draw > 0L)) d[d$draw > 0L, ] else d
  agg <- stats::aggregate(d[[value]], d[by], stats::median)
  names(agg)[ncol(agg)] <- value
  agg
}

.spread_out <- function(y, gap) {
  o <- order(y); z <- y[o]
  for (i in seq_along(z)[-1L]) if (z[i] - z[i - 1L] < gap) z[i] <- z[i - 1L] + gap
  y[o] <- z
  y
}

.draw_spread <- function(eff, col, nm, lwd = 2.2, lty = 1, ...) {
  s <- .effect_centre(eff$spread, c("predictor", "x"))
  s <- s[s$predictor != "geographic_distance", ]
  s <- s[order(s$predictor, s$x), ]
  vars <- unique(s$predictor)
  xr <- range(s$x)
  yr <- c(0, max(s$value, na.rm = TRUE)); neg <- min(s$value, na.rm = TRUE)
  if (neg < 0) yr[1L] <- neg
  graphics::par(mar = c(4, 4.2, 1.4, 1.2), mgp = c(2.4, .7, 0), las = 1)
  plot(NA, xlim = c(xr[1L], xr[2L] + .28 * diff(xr)), ylim = yr + c(0, .04 * diff(yr)), xlab = "Variable z-score",
       ylab = "Partial ecological distance", bty = "l")
  ends <- NULL
  for (v in vars) {
    d <- s[s$predictor == v, ]
    graphics::lines(d$x, d$value, col = col[[v]], lwd = lwd, lty = lty)
    ends <- rbind(ends, data.frame(v = v, x = d$x[nrow(d)], y = d$value[nrow(d)]))
  }
  gap <- .045 * diff(yr)
  graphics::text(ends$x + .015 * diff(xr), .spread_out(ends$y, gap), nm(ends$v), col = col[ends$v], pos = 4, cex = .8, offset = .15, xpd = NA)
  graphics::mtext(paste0("Spread (", eff$component, ", link scale)"), 3, .2, adj = 0, cex = .85, font = 2)
}

.draw_position <- function(eff, col, nm, width) {
  p <- eff$position
  vars <- unique(p$predictor)
  pos <- c("high", "low")
  has_draws <- any(p$draw > 0L)
  base <- if (has_draws) p[p$draw > 0L, ] else p
  centre <- .effect_centre(p, c("predictor", "position"))
  width <- sort(width)
  q <- function(w, side) stats::aggregate(base$value, base[c("predictor", "position")],
    function(v) stats::quantile(v, if (side == "lo") (1 - w) / 2 else 1 - (1 - w) / 2, names = FALSE))
  lab <- nm(rev(vars))
  yi <- stats::setNames(seq_along(vars), rev(vars)); dodge <- c(high = .17, low = -.17)
  xr <- range(c(centre$value, if (has_draws) unlist(lapply(width, function(w) c(q(w, "lo")$x, q(w, "hi")$x)))), 0)
  graphics::par(mar = c(4, max(6, 1.2 + .55 * max(nchar(lab))), 1.4, 1.2), mgp = c(2.4, .7, 0), las = 1)
  plot(NA, xlim = xr + c(-.05, .05) * diff(xr), ylim = c(.5, length(vars) + .5), yaxt = "n", xlab = "Position effect (link scale)", ylab = "", bty = "l")
  graphics::axis(2, at = seq_along(vars), labels = lab, tick = FALSE)
  graphics::abline(v = 0, lwd = .8)
  mk <- c(high = 19, low = 1)
  for (pn in pos) for (v in vars) {
    y <- yi[[v]] + dodge[[pn]]
    cen <- centre$value[centre$predictor == v & centre$position == pn]
    if (has_draws) for (k in seq_along(width)) {
      lo <- q(width[k], "lo"); hi <- q(width[k], "hi")
      a <- lo$x[lo$predictor == v & lo$position == pn]; b <- hi$x[hi$predictor == v & hi$position == pn]
      graphics::segments(a, y, b, y, col = col[[v]], lwd = c(3.2, 1.2)[min(k, 2L)] * (if (k == 1L) 1 else 1))
    }
    graphics::points(cen, y, pch = mk[[pn]], col = col[[v]], bg = "white", cex = 1.15)
  }
  graphics::legend("bottomright", c(paste0("high (+", eff$contrast, " SD)"), paste0("low (-", eff$contrast, " SD)")),
                   pch = mk, bty = "n", cex = .75, pt.bg = "white")
  graphics::mtext(paste0("Position (", eff$component, ", link scale)"), 3, .2, adj = 0, cex = .85, font = 2)
}

.draw_distance <- function(eff, col) {
  s <- .effect_centre(eff$spread[eff$spread$predictor == "geographic_distance", ], c("predictor", "x"))
  graphics::par(mar = c(4, 4.2, 1.4, 1.2), mgp = c(2.4, .7, 0), las = 1)
  plot(s$x, s$value, type = "l", lwd = 2.2, col = col[["geographic_distance"]], xlab = "Geographic distance", ylab = "",
       ylim = c(0, max(s$value, na.rm = TRUE) * 1.04), bty = "l")
  graphics::mtext("Geographic distance", 3, .2, adj = 0, cex = .85, font = 2)
}
