#' Bayesian-bootstrap refits of an st_model
#'
#' Step 3 (optional) of `st_combinations()` -> `st_model()` -> `st_bootstrap()` -> `st_effects()` / `st_plot()`. Draws Dirichlet(1) weights over **sites**, gives each
#' combination the product of the weights of its sites, and refits the model with the same formula, basis and penalty. This is the uncertainty used by `st_effects()` and `st_plot()`.
#'
#' @md
#' @param model An `st_model`.
#' @param B Number of draws.
#' @param seed Random seed.
#' @return An object of class `st_boot`: `coefficients`, a list of `B` named coefficient vectors on the design scale (same names as `model$coefficients`).
#' @export
st_bootstrap <- function(model, B = 100L, seed = 8L) {
  stopifnot(inherits(model, "st_model")); cb <- model$combinations; spec <- model$spec
  d <- .st_design(cb, spec, model$fit$basis, seq_len(nrow(cb$idx))); cols <- .st_cols(d, spec)
  free <- d$columns$name[d$columns$group == "nuisance"]; i <- .zst_valid(list(y = cb$y), d); key <- .zst_keys(cb$p); n <- length(cb$p$sites); set.seed(seed)
  co <- lapply(seq_len(B), function(b) {
    w <- stats::rexp(n); w <- n * w / sum(w)
    imp <- Reduce(`*`, lapply(seq_len(ncol(cb$idx)), function(j) w[key$site[cb$idx[, j]]]))
    wt <- .zst_weights(cb$class[i], "balanced", cb$natural, importance = imp[i])
    prep <- .zst_prepare(d$x[i, cols, drop = FALSE], wt)
    fit <- .zst_fractional(prep$X, cb$y[i], wt, ifelse(colnames(prep$X)[-1L] %in% free, 0, model$lambda))
    setNames(fit$coef[-1] / prep$scale, names(prep$center))
  })
  structure(list(coefficients = co, B = B, seed = seed), class = "st_boot")
}

#' Spread, position and space effects of an st_model
#'
#' Tidy extraction of the three kinds of effect a fitted `st_model` attaches to its terms, on the link (logit) scale.
#'
#' * **Spread** is the GDM-style partial ecological distance: for a predictor, `f(z) = sum_k beta_k I_k(z)` of the I-splines of its standardised value `z`, starting at 0 at the lowest value.
#'   Unlike the MS-GDUM the coefficients are not constrained to be non-negative, so a curve can decrease.
#' * **Position** is the signed effect of where a combination sits along the gradient (including curvature): the change in the linear predictor of a combination of identical sites
#'   (zero spread) located `contrast` standard deviations above or below the reference mean, relative to one at the reference mean, all other terms held at the reference.
#' * **Space**: for `lonlat`, `xy` and `distance` tables the curve `beta * log(1 + d)` against distance (km for lonlat); for `eigenvectors` the effect of a one-SD increase of each
#'   vector's spread among the combined sites.
#'
#' @md
#' @param model An `st_model`.
#' @param boot Optional `st_bootstrap()` result; effects are then returned for every draw as well as the full-data fit.
#' @param predictors Optional predictors to keep.
#' @param n Points per spread or distance curve.
#' @param contrast Distance, in standard deviations, of the high and low position from the reference mean.
#' @return An object of class `st_effects`: data frames `spread` (draw, predictor, x, value, total), `position` (draw, predictor, position, value; NULL when no predictor has
#'   a position term), `distance` (draw, term, x, value) and `vectors` (draw, term, value); `draw` is 0 for the full-data fit and 1..B for the bootstrap.
#' @export
st_effects <- function(model, boot = NULL, predictors = NULL, n = 100L, contrast = 1) {
  stopifnot(inherits(model, "st_model")); if (!is.null(boot)) stopifnot(inherits(boot, "st_boot"))
  cb <- model$combinations; basis <- model$fit$basis; vars <- basis$vars
  if (!is.null(predictors)) { if (!all(predictors %in% vars)) stop("Unknown predictor: ", paste(setdiff(predictors, vars), collapse = ", ")); vars <- predictors }
  sets <- c(list(model$coefficients), if (!is.null(boot)) boot$coefficients)
  q <- cb$q; ref <- basis$native
  has_pos <- vapply(basis$vars, function(v) any(paste0(v, c(":P", ":Q")) %in% names(model$coefficients)), TRUE)
  # synthetic sets of q identical sites: reference, then low/high for each predictor (zero spread, zero distance)
  scen <- data.frame(predictor = NA_character_, position = "reference", z = 0)
  for (v in vars[has_pos[vars]]) scen <- rbind(scen, data.frame(predictor = v, position = c("low", "high"), z = c(-1, 1) * contrast))
  Zs <- matrix(0, nrow(scen), length(basis$vars), dimnames = list(NULL, basis$vars)); for (r in seq_len(nrow(scen))) if (!is.na(scen$predictor[r])) Zs[r, scen$predictor[r]] <- scen$z[r]
  env <- Zs; for (v in basis$vars) env[, v] <- ref$center[[v]] + Zs[, v] * ref$scale[[v]]
  Xs <- NULL
  if (nrow(scen) > 1L) {
    E <- env[rep(seq_len(nrow(env)), each = q), , drop = FALSE]
    idx <- matrix(seq_len(nrow(E)), nrow(env), q, byrow = TRUE); storage.mode(idx) <- "integer"
    des <- ugdm_design(E, idx, ref = list(environment_basis = ref))
    Xs <- matrix(0, nrow(scen), 0L)
    for (j in seq_along(basis$vars)) {
      knot <- attr(ref$splines[[j]], "Boundary.knots")
      Xs <- cbind(Xs, des$Xpos[, j], q * pmin(pmax(Zs[, j], knot[1]), knot[2])^2)
      colnames(Xs)[ncol(Xs) - 1:0] <- paste0(basis$vars[j], c(":P", ":Q"))
    }
  }
  spread <- do.call(rbind, lapply(seq_along(sets), function(i) do.call(rbind, lapply(vars, function(v) {
    cf <- sets[[i]][paste0(v, ":S", 1:3)]; if (anyNA(cf)) return(NULL)
    sp <- ref$splines[[match(v, basis$vars)]]; bk <- attr(sp, "Boundary.knots"); z <- seq(bk[1], bk[2], length.out = n)
    val <- drop(suppressWarnings(stats::predict(sp, z))[, 1:3] %*% cf)
    data.frame(draw = i - 1L, predictor = v, x = z, value = val, total = sum(cf), stringsAsFactors = FALSE)
  }))))
  position <- if (!is.null(Xs)) do.call(rbind, lapply(seq_along(sets), function(i) {
    cn <- intersect(colnames(Xs), names(sets[[i]])); eta <- drop(Xs[, cn, drop = FALSE] %*% sets[[i]][cn]); k <- scen$position != "reference"
    data.frame(draw = i - 1L, predictor = scen$predictor[k], position = scen$position[k], value = eta[k] - eta[scen$position == "reference"], stringsAsFactors = FALSE)
  }))
  distance <- NULL; vectors <- NULL
  for (s in model$spec$space) {
    t <- cb$space[[s$name]]
    if (t$type == "eigenvectors") {
      sc <- .st_space_cols(cb, cb$idx, list(space = list(s))); sdv <- apply(sc, 2, stats::sd)
      cn <- colnames(sc)
      vectors <- rbind(vectors, do.call(rbind, lapply(seq_along(sets), function(i) data.frame(draw = i - 1L, term = sub("^space:", "", cn), value = unname(sets[[i]][cn]) * sdv, stringsAsFactors = FALSE))))
    } else {
      dmax <- switch(t$type, lonlat = max(coords_dist(t$x[, c("lon", "lat")], lonlat = TRUE)), xy = max(stats::dist(t$x)), distance = max(t$x))
      d <- seq(0, dmax, length.out = n)
      distance <- rbind(distance, do.call(rbind, lapply(seq_along(sets), function(i) data.frame(draw = i - 1L, term = s$name, x = d,
                       value = unname(sets[[i]][paste0("space:", s$name)]) * log1p(d), stringsAsFactors = FALSE))))
    }
  }
  vectors <- if (!is.null(vectors)) vectors[!is.na(vectors$value), ]
  structure(list(spread = spread, position = position, distance = distance, vectors = vectors, contrast = contrast, n_draws = length(sets) - 1L), class = "st_effects")
}
#' @rdname st_effects
#' @param x An `st_effects` object.
#' @param ... Unused.
#' @export
print.st_effects <- function(x, ...) {
  cat("Spread, position and space effects (link scale), ", x$n_draws, " bootstrap draw(s)\n", sep = "")
  if (!is.null(x$spread) && nrow(x$spread)) { mx <- x$spread[x$spread$draw == 0L, ]; mx <- mx[!duplicated(mx$predictor), ]; cat("Spread: curve maximum (sum of I-spline coefficients)\n"); print(setNames(round(mx$total, 3), mx$predictor)) }
  if (!is.null(x$position)) { p <- x$position[x$position$draw == 0L, ]; cat("Position: +/-", x$contrast, " SD from the reference mean\n", sep = ""); print(setNames(round(p$value, 3), paste(p$predictor, p$position))) }
  if (!is.null(x$vectors)) { v <- x$vectors[x$vectors$draw == 0L, ]; cat("Eigenvector spread: effect of +1 SD\n"); print(setNames(round(v$value, 3), v$term)) }
  invisible(x)
}

#' Plot the spread, position and space effects of an st_model
#'
#' Spread as GDM-style partial-ecological-distance curves (left), position as a forest plot with intervals (middle), and space (right): distance curves for `lonlat`, `xy` and
#' `distance` tables, and a forest of one-SD effects for eigenvector tables. With `boot` the curves and points are medians over the bootstrap draws and the forest adds the
#' intervals in `width`; without it the full-data fit is shown with no intervals. Base graphics; the data are returned invisibly.
#'
#' @md
#' @param x An `st_model`, or the result of `st_effects()`.
#' @param which `"both"` (default; every panel that exists), `"spread"`, `"position"` or `"space"`.
#' @param boot Optional `st_bootstrap()` result (ignored when `x` is already an `st_effects`).
#' @param width Interval widths for the position forest, widest last; the thick bar is the first, the thin bar the last.
#' @param colors Colours for the predictors and space terms, recycled; a term keeps its colour in every panel.
#' @param labels Optional named character vector of display names.
#' @param layout If `TRUE` (default) the function sets the plot layout itself; `FALSE` draws into a layout of your own.
#' @inheritParams st_effects
#' @param ... Graphical parameters for the spread curves (`lwd`, `lty`).
#' @return The `st_effects` data, invisibly.
#' @export
#' @examples
#' \dontrun{
#' m <- st_model(~ ., st_combinations(comm, pred, space = xy))
#' st_plot(m)                              # full-data fit
#' st_plot(m, boot = st_bootstrap(m, 100)) # medians and intervals over the bootstrap
#' st_plot(m, which = "spread")
#' }
st_plot <- function(x, which = c("both", "spread", "position", "space"), boot = NULL, predictors = NULL, contrast = 1, width = c(.66, .95),
                    colors = NULL, labels = NULL, layout = TRUE, ...) {
  which <- match.arg(which)
  if (!is.numeric(width) || length(width) < 1L || any(width <= 0 | width >= 1)) stop("`width` must hold interval probabilities strictly between 0 and 1.")
  eff <- if (inherits(x, "st_effects")) x else st_effects(x, boot, predictors, contrast = contrast)
  have <- c(spread = !is.null(eff$spread) && nrow(eff$spread) > 0, position = !is.null(eff$position), space = !is.null(eff$distance), vectors = !is.null(eff$vectors))
  if (which != "both" && !have[[which]] && !(which == "space" && have[["vectors"]])) stop("No ", which, " effects in this model.")
  panels <- switch(which, both = names(have)[have], spread = "spread", position = "position", space = names(have)[have & names(have) %in% c("space", "vectors")])
  terms <- unique(c(eff$spread$predictor, eff$position$predictor, eff$distance$term, eff$vectors$term))
  pal <- if (is.null(colors)) c("#226B8A", "#9A4D24", "#58734D", "#75568B", "#505050", "#B58B00", "#8A2D5B") else colors
  col <- setNames(rep_len(pal, length(terms)), terms)
  nm <- function(v) { out <- v; i <- v %in% names(labels); out[i] <- labels[v[i]]; out }
  if (layout) {
    old <- graphics::par(no.readonly = TRUE); on.exit(graphics::par(old))
    if (length(panels) > 1L) graphics::layout(matrix(seq_along(panels), 1L), widths = c(1.45, 1, .8, .8)[seq_along(panels)])
  }
  if ("spread" %in% panels) .st_draw_spread(eff, col, nm, ...)
  if ("position" %in% panels) .st_draw_forest(eff$position, "predictor", "position", col, nm, width, "Position effect (link scale)", "Position (link scale)", eff$contrast)
  if ("space" %in% panels) .st_draw_distance(eff, col, nm)
  if ("vectors" %in% panels) .st_draw_forest(eff$vectors, "term", NULL, col, nm, width, "Effect of +1 SD spread (link scale)", "Spatial eigenvectors", eff$contrast)
  invisible(eff)
}
#' @rdname st_plot
#' @export
plot.st_model <- function(x, ...) st_plot(x, ...)
#' @rdname st_plot
#' @export
plot.st_effects <- function(x, ...) st_plot(x, ...)

.st_centre <- function(d, by, value = "value") {
  d <- if (any(d$draw > 0L)) d[d$draw > 0L, ] else d
  agg <- stats::aggregate(d[[value]], d[by], stats::median); names(agg)[ncol(agg)] <- value; agg
}
.st_spread_out <- function(y, gap) { o <- order(y); z <- y[o]; for (i in seq_along(z)[-1L]) if (z[i] - z[i - 1L] < gap) z[i] <- z[i - 1L] + gap; y[o] <- z; y }

.st_draw_spread <- function(eff, col, nm, lwd = 2.2, lty = 1, ...) {
  s <- .st_centre(eff$spread, c("predictor", "x")); s <- s[order(s$predictor, s$x), ]; vars <- unique(s$predictor)
  xr <- range(s$x); yr <- c(min(0, s$value, na.rm = TRUE), max(s$value, na.rm = TRUE))
  graphics::par(mar = c(4, 4.2, 1.4, 1.2), mgp = c(2.4, .7, 0), las = 1)
  plot(NA, xlim = c(xr[1L], xr[2L] + .28 * diff(xr)), ylim = yr + c(0, .04 * diff(yr)), xlab = "Variable z-score", ylab = "Partial ecological distance", bty = "l")
  ends <- NULL
  for (v in vars) { d <- s[s$predictor == v, ]; graphics::lines(d$x, d$value, col = col[[v]], lwd = lwd, lty = lty); ends <- rbind(ends, data.frame(v = v, x = d$x[nrow(d)], y = d$value[nrow(d)])) }
  graphics::text(ends$x + .015 * diff(xr), .st_spread_out(ends$y, .045 * diff(yr)), nm(ends$v), col = col[ends$v], pos = 4, cex = .8, offset = .15, xpd = NA)
  graphics::mtext("Spread (link scale)", 3, .2, adj = 0, cex = .85, font = 2)
}

# Forest plot. With `sub` (position) each term has a high and a low row; without it one row per term.
.st_draw_forest <- function(p, term, sub, col, nm, width, xlab, title, contrast) {
  vars <- unique(p[[term]]); has_draws <- any(p$draw > 0L); base <- if (has_draws) p[p$draw > 0L, ] else p
  by <- c(term, sub); centre <- .st_centre(p, by); width <- sort(width)
  q <- function(w, side) stats::aggregate(base$value, base[by], function(v) stats::quantile(v, if (side == "lo") (1 - w) / 2 else 1 - (1 - w) / 2, names = FALSE))
  lab <- nm(rev(vars)); yi <- setNames(seq_along(vars), rev(vars))
  levs <- if (is.null(sub)) "all" else c("high", "low"); dodge <- if (is.null(sub)) c(all = 0) else c(high = .17, low = -.17)
  xr <- range(c(centre$value, if (has_draws) unlist(lapply(width, function(w) c(q(w, "lo")$x, q(w, "hi")$x)))), 0)
  graphics::par(mar = c(4, max(6, 1.2 + .55 * max(nchar(lab))), 1.4, 1.2), mgp = c(2.4, .7, 0), las = 1)
  plot(NA, xlim = xr + c(-.05, .05) * diff(xr), ylim = c(.5, length(vars) + .5), yaxt = "n", xlab = xlab, ylab = "", bty = "l")
  graphics::axis(2, at = seq_along(vars), labels = lab, tick = FALSE); graphics::abline(v = 0, lwd = .8)
  mk <- c(high = 19, low = 1, all = 19)
  for (pn in levs) for (v in vars) {
    y <- yi[[v]] + dodge[[pn]]; ok <- function(d) d[[term]] == v & (if (is.null(sub)) TRUE else d[[sub]] == pn)
    cen <- centre$value[ok(centre)]
    if (has_draws) for (k in seq_along(width)) {
      lo <- q(width[k], "lo"); hi <- q(width[k], "hi")
      graphics::segments(lo$x[ok(lo)], y, hi$x[ok(hi)], y, col = col[[v]], lwd = c(3.2, 1.2)[min(k, 2L)])
    }
    graphics::points(cen, y, pch = mk[[pn]], col = col[[v]], bg = "white", cex = 1.15)
  }
  if (!is.null(sub)) graphics::legend("bottomright", c(paste0("high (+", contrast, " SD)"), paste0("low (-", contrast, " SD)")), pch = mk[1:2], bty = "n", cex = .75, pt.bg = "white")
  graphics::mtext(title, 3, .2, adj = 0, cex = .85, font = 2)
}

.st_draw_distance <- function(eff, col, nm) {
  s <- .st_centre(eff$distance, c("term", "x")); s <- s[order(s$term, s$x), ]; terms <- unique(s$term)
  graphics::par(mar = c(4, 4.2, 1.4, 1.2), mgp = c(2.4, .7, 0), las = 1)
  plot(NA, xlim = range(s$x), ylim = range(c(0, s$value)), xlab = "Distance", ylab = "", bty = "l")
  for (t in terms) { d <- s[s$term == t, ]; graphics::lines(d$x, d$value, lwd = 2.2, col = col[[t]]) }
  if (length(terms) > 1L) graphics::legend("topleft", nm(terms), col = col[terms], lwd = 2.2, bty = "n", cex = .75)
  graphics::mtext("Space (link scale)", 3, .2, adj = 0, cex = .85, font = 2)
}
