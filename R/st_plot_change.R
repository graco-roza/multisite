# Plots for the change workflow. Base graphics; every function returns the data it drew, invisibly. Homogenisation is drawn in brown, differentiation in blue, net change in black.
.st_palette <- c(hom = "#9A4D24", dif = "#226B8A", net = "#202020", light_hom = "#D9B8A5", light_dif = "#A9C7D6", grey = "#8C8C8C")
.st_lab <- function(v, labels) { o <- v; i <- v %in% names(labels); o[i] <- labels[v[i]]; o }

#' Plot the trajectories of homogenisation and differentiation
#'
#' Draws, for each pair of dates, the **gross homogenising** change (`-H`, below zero), the **gross differentiating** change (`F`, above zero) and the **net** change (`N = F - H`, equal to the change in dissimilarity).
#' A net change near zero with large gross changes is cancellation (see [st_decompose()]). With `parts = TRUE` the gross changes are split into the four parts: homogenising losses and gains below zero, differentiating losses and gains above.
#' Optionally a published or external trajectory can be overlaid with `reference`.
#'
#' @param x An `st_decomposition` from [st_decompose()].
#' @param level `"contrasts"` (default; one point per pair of dates, the mean over its combinations) or `"combinations"` (every combination as a faint point, with the contrast means on top).
#' @param parts If `TRUE`, draw stacked bars of the four parts instead of lines.
#' @param reference Optional data frame with columns `time` and `value` (and optionally `label`), drawn as grey points and a line, for example a published trend in net change.
#' @param time Which date of a pair to place it at: `"initial"`, `"final"` or `"middle"` (default).
#' @param metacommunity Optional name(s) of the metacommunity(ies) to draw. With several metacommunities and no choice, the equal-weight mean over metacommunities at each date is drawn.
#' @param ... Unused.
#' @return The plotted data (one row per pair of dates), invisibly.
#' @seealso [st_decompose()]
#' @md
#' @export
plot.st_decomposition <- function(x, level = c("contrasts", "combinations"), parts = FALSE, reference = NULL, time = c("middle", "initial", "final"), metacommunity = NULL, ...) {
  level <- match.arg(level); time <- match.arg(time); d <- x$contrasts; cb <- x$combinations
  if (!is.null(metacommunity)) { if (!all(metacommunity %in% d$metacommunity)) stop("Unknown metacommunity."); d <- d[d$metacommunity %in% metacommunity, ]; cb <- cb[cb$metacommunity %in% metacommunity, ] }
  tt <- switch(time, initial = d$initial, final = d$final, middle = (d$initial + d$final) / 2); d$time <- tt
  if (length(unique(d$metacommunity)) > 1L) { cols <- c("LH", "LD", "GH", "GD", "D0", "D1"); d <- stats::aggregate(d[cols], list(time = d$time), mean); d$H <- -(d$LH + d$GH); d$F <- d$LD + d$GD; d$N <- d$F - d$H; tt <- d$time }
  ylim <- range(c(-d$H, d$F, d$N, 0, if (!is.null(reference)) reference$value)); ylim <- ylim + c(-.08, .08) * diff(ylim)
  op <- graphics::par(mar = c(4, 4.6, 2, 1), mgp = c(2.4, .7, 0), las = 1); on.exit(graphics::par(op))
  ord <- order(tt); xr <- range(tt); pad <- if (diff(xr) > 0) .04 * diff(xr) else 1
  plot(NA, xlim = xr + c(-pad, pad) * (if (parts) 3 else 1), ylim = ylim, xlab = "Date", ylab = "Change in dissimilarity", bty = "l")
  graphics::abline(h = 0, lwd = .8)
  if (level == "combinations") { ct <- switch(time, initial = cb$initial, final = cb$final, middle = (cb$initial + cb$final) / 2)
    graphics::points(ct, cb$N, pch = 16, cex = .35, col = grDevices::adjustcolor(.st_palette[["net"]], .12)) }
  if (parts) {
    w <- if (nrow(d) > 1) min(diff(sort(unique(tt)))) * .6 else 1; w <- w / 2
    for (i in seq_len(nrow(d))) { graphics::rect(tt[i] - w, 0, tt[i] + w, d$LD[i], col = .st_palette[["light_dif"]], border = NA); graphics::rect(tt[i] - w, d$LD[i], tt[i] + w, d$LD[i] + d$GD[i], col = .st_palette[["dif"]], border = NA)
      graphics::rect(tt[i] - w, 0, tt[i] + w, d$LH[i], col = .st_palette[["light_hom"]], border = NA); graphics::rect(tt[i] - w, d$LH[i], tt[i] + w, d$LH[i] + d$GH[i], col = .st_palette[["hom"]], border = NA) }
    graphics::legend("topright", c("differentiation: gains", "differentiation: losses", "homogenisation: losses", "homogenisation: gains", "net change"), fill = c(.st_palette[["dif"]], .st_palette[["light_dif"]], .st_palette[["light_hom"]], .st_palette[["hom"]], NA),
                     border = NA, pch = c(NA, NA, NA, NA, 17), col = c(NA, NA, NA, NA, .st_palette[["net"]]), bty = "n", cex = .75)
  } else {
    graphics::lines(tt[ord], d$F[ord], col = .st_palette[["dif"]], lwd = 2.2); graphics::points(tt, d$F, pch = 19, col = .st_palette[["dif"]])
    graphics::lines(tt[ord], -d$H[ord], col = .st_palette[["hom"]], lwd = 2.2); graphics::points(tt, -d$H, pch = 19, col = .st_palette[["hom"]])
    graphics::legend("topright", c("gross differentiation (F)", "gross homogenisation (-H)", "net change (N)"), col = c(.st_palette[["dif"]], .st_palette[["hom"]], .st_palette[["net"]]), lwd = c(2.2, 2.2, 1.6), pch = c(19, 19, 17), bty = "n", cex = .75)
  }
  graphics::lines(tt[ord], d$N[ord], col = .st_palette[["net"]], lwd = 1.6); graphics::points(tt, d$N, pch = 17, col = .st_palette[["net"]], cex = 1.1)
  if (!is.null(reference)) { stopifnot(all(c("time", "value") %in% names(reference))); r <- reference[order(reference$time), ]; graphics::lines(r$time, r$value, col = .st_palette[["grey"]], lty = 2, lwd = 1.6); graphics::points(r$time, r$value, pch = 1, col = .st_palette[["grey"]], cex = 1.2)
    graphics::legend("bottomright", if (is.null(reference$label)) "reference" else reference$label[1], pch = 1, lty = 2, col = .st_palette[["grey"]], bty = "n", cex = .75) }
  invisible(d)
}

#' Plot the fitted response of homogenisation and differentiation along each gradient
#'
#' One panel for each predictor (rows) and each of the four quantities that were varied (columns: initial position, initial spread, change in position, change in spread), in the original units of the
#' predictor. The curves show the fitted gross homogenisation `H` (brown), gross differentiation `F` (blue) and net change `N` (black). Panels that are not supported (see [st_response()]) say so.
#' Points flagged `extreme_flag` are hollow. These are fitted associations, not causal effects.
#'
#' @param x An `st_response` object.
#' @param responses Which of `"H"`, `"F"`, `"N"`, `"A"` to draw (default `H`, `F` and `N`).
#' @param labels Optional named character vector of display names for the predictors.
#' @param ... Unused.
#' @return The plotted curve data, invisibly.
#' @seealso [st_response()]
#' @md
#' @export
plot.st_response <- function(x, responses = c("H", "F", "N"), labels = NULL, ...) {
  cv <- x$curves; if (is.null(cv) || !nrow(cv)) stop("No supported response curves to plot.")
  vars <- unique(x$status$variable); feats <- c("init_position", "init_spread", "change_position", "change_spread"); ftit <- c("Initial position", "Initial spread", "Change in position", "Change in spread")
  col <- c(H = .st_palette[["hom"]], F = .st_palette[["dif"]], N = .st_palette[["net"]], A = .st_palette[["grey"]])
  op <- graphics::par(mfrow = c(length(vars), 4), mar = c(3.4, 3.6, 1.8, .6), mgp = c(2.1, .65, 0), oma = c(0, 0, 0, 0), las = 1); on.exit(graphics::par(op))
  yl <- range(unlist(cv[responses]), 0, na.rm = TRUE)
  for (v in vars) for (k in seq_along(feats)) {
    d <- cv[cv$variable == v & cv$feature == feats[k], ]; d <- d[order(d$gradient_value), ]
    plot(NA, xlim = if (nrow(d)) range(d$gradient_value) else c(0, 1), ylim = yl, xlab = if (k == 1L) "" else "", ylab = if (k == 1L) .st_lab(v, labels) else "", bty = "l", cex.axis = .8)
    if (match(v, vars) == 1L) graphics::mtext(ftit[k], 3, .4, cex = .8, font = 2)
    if (!nrow(d)) { st <- x$status$status[x$status$variable == v & x$status$feature == feats[k]]; graphics::text(mean(graphics::par("usr")[1:2]), mean(graphics::par("usr")[3:4]), if (length(st) && st[1] == "not in the model") "not in the model" else "not supported", col = .st_palette[["grey"]], cex = .8); next }
    graphics::abline(h = 0, lwd = .6, col = "grey70")
    for (r in responses) { graphics::lines(d$gradient_value, d[[r]], col = col[[r]], lwd = 2); graphics::points(d$gradient_value, d[[r]], pch = ifelse(d$extreme_flag, 1, 19), col = col[[r]], cex = .5) }
    if (match(v, vars) == 1L && k == 1L) graphics::legend("topleft", responses, col = col[responses], lwd = 2, bty = "n", cex = .7)
  }
  invisible(cv)
}

#' Plot the environmental contributions to change, and the compensation among them
#'
#' **Contributions** (left): for each predictor, the fitted contribution of its observed change to homogenisation (`E_H`, drawn to the left, brown) and to differentiation (`E_F`, to the right, blue),
#' the net contribution `E_N = E_F - E_H` (black mark), and at the bottom the combined net environmental contribution of all predictors next to the observed net change `N`.
#' **Compensation** (right): for the whole set of sites and for each pair of dates, the gross environmental contribution `G_env` is split into the part that cancels **within** predictors, the part that cancels **between**
#' predictors, and what remains as the net environmental contribution. Contributions are fitted associations, not causal effects. See [st_contributions()].
#'
#' @param x An `st_contributions` object.
#' @param which `"both"` (default), `"contributions"` or `"compensation"`.
#' @param labels Optional named character vector of display names for the predictors.
#' @param metacommunity Optional name of one metacommunity to draw. By default, with several metacommunities, the overall contributions and one compensation bar per metacommunity are drawn.
#' @param ... Unused.
#' @return A list with the plotted `contributions` and `compensation` data, invisibly.
#' @seealso [st_contributions()]
#' @md
#' @export
plot.st_contributions <- function(x, which = c("both", "contributions", "compensation"), labels = NULL, metacommunity = NULL, ...) {
  which <- match.arg(which); multi <- !is.null(x$by_overall)
  if (!is.null(metacommunity)) { if (length(metacommunity) != 1L || !metacommunity %in% x$by_metacommunity$metacommunity) stop("Choose one existing metacommunity."); R <- x$by_metacommunity[x$by_metacommunity$metacommunity == metacommunity, ]; cp <- x$compensation[x$compensation$metacommunity == metacommunity, ]; multi <- FALSE }
  else if (multi) { R <- x$by_overall; cp <- x$compensation[x$compensation$level %in% c("overall", "metacommunity"), ] }
  else { R <- x$by_metacommunity; cp <- x$compensation }
  if (which == "both") { op <- graphics::par(mfrow = c(1, 2)); on.exit(graphics::par(op)) }
  if (which != "compensation") {
    nv <- nrow(R); lab <- c(.st_lab(R$predictor, labels), "Net (all predictors)"); EH <- c(R$E_H, sum(R$E_H)); EF <- c(R$E_F, sum(R$E_F)); EN <- EF - EH; y <- rev(seq_along(lab))
    xr <- range(c(-EH, EF, EN, R$observed_N[1], 0)); xr <- xr + c(-.08, .08) * diff(xr)
    graphics::par(mar = c(4, max(8, .6 * max(nchar(lab)) + 2), 4.2, 1), mgp = c(2.4, .7, 0), las = 1)
    plot(NA, xlim = xr, ylim = c(.4, length(lab) + .6), yaxt = "n", xlab = "Contribution to the change in dissimilarity", ylab = "", bty = "l")
    graphics::axis(2, at = y, labels = lab, tick = FALSE); graphics::abline(v = 0, lwd = .8); graphics::abline(h = 1.5, lty = 3, col = "grey70")
    graphics::rect(-EH, y - .28, 0, y + .28, col = .st_palette[["hom"]], border = NA); graphics::rect(0, y - .28, EF, y + .28, col = .st_palette[["dif"]], border = NA)
    graphics::points(EN, y, pch = 18, cex = 1.5, col = .st_palette[["net"]]); graphics::points(R$observed_N[1], 1, pch = 4, cex = 1.3, lwd = 2, col = .st_palette[["grey"]])
    graphics::legend("top", c("homogenisation (E_H)", "differentiation (E_F)", "net (E_N)", "observed net"), fill = c(.st_palette[["hom"]], .st_palette[["dif"]], NA, NA), border = NA, pch = c(NA, NA, 18, 4), col = c(NA, NA, .st_palette[["net"]], .st_palette[["grey"]]), bty = "n", cex = .65, ncol = 2, inset = c(0, -.2), xpd = NA)
    graphics::mtext("Environmental contributions", 3, 3.1, adj = 0, font = 2, cex = .85)
  }
  if (which != "contributions") {
    cp$label <- ifelse(cp$level == "overall", "Overall", ifelse(cp$level == "metacommunity", if (multi) cp$metacommunity else "Whole set", paste("Pair", cp$period))); cp <- cp[order(cp$level == "contrast", cp$level != "overall", cp$period), ]
    resid <- pmax(cp$G_env - cp$K_total, 0); M <- rbind(Within = cp$K_within_predictors, Between = cp$K_between_predictors, Net = resid); colnames(M) <- cp$label
    graphics::par(mar = c(4, 6, 4.2, 1), mgp = c(2.4, .7, 0), las = 1)
    graphics::barplot(M, horiz = TRUE, col = c(.st_palette[["light_hom"]], .st_palette[["light_dif"]], .st_palette[["net"]]), border = NA, xlab = "Gross environmental contribution (G_env)", names.arg = cp$label, cex.names = .8, legend.text = FALSE)
    graphics::legend("top", c("cancels within predictors", "cancels between predictors", "net contribution"), fill = c(.st_palette[["light_hom"]], .st_palette[["light_dif"]], .st_palette[["net"]]), border = NA, bty = "n", cex = .65, ncol = 2, inset = c(0, -.2), xpd = NA)
    graphics::mtext("Compensation", 3, 3.1, adj = 0, font = 2, cex = .85)
  }
  invisible(list(contributions = R, compensation = cp))
}

#' Plot the in-sample explanatory performance of a change model
#'
#' Left: deviance explained for each of the four parts by the full model and by the baseline (nuisance-only) model, so the gain from the environment is the difference. Right: in-sample R2 of the derived
#' gross homogenisation `H`, gross differentiation `F`, gross change `A` and net change `N`, full against baseline. Everything is in sample; there is no cross-validation. See [st_change_model()].
#'
#' @param x An `st_change_model` object.
#' @param ... Unused.
#' @return The plotted data, invisibly.
#' @seealso [st_change_model()]
#' @md
#' @export
plot.st_change_model <- function(x, ...) {
  dv <- x$deviance; if (is.null(dv) || !nrow(dv)) stop("No estimable components.")
  op <- graphics::par(mfrow = c(1, 2), mar = c(4, 4.4, 2, 1), mgp = c(2.4, .7, 0), las = 1); on.exit(graphics::par(op))
  M <- rbind(Baseline = dv$D2_nuisance, "Baseline + environment" = dv$D2_full); colnames(M) <- dv$component
  graphics::barplot(pmax(M, 0), beside = TRUE, col = c("grey75", .st_palette[["dif"]]), border = NA, ylim = c(0, max(1e-9, M, na.rm = TRUE) * 1.35), ylab = "Deviance explained", legend.text = rownames(M), args.legend = list(x = "topleft", bty = "n", cex = .75, border = NA))
  graphics::mtext("Four components", 3, .3, adj = 0, font = 2, cex = .85)
  if (!is.null(x$derived)) { r <- x$derived; M2 <- rbind(Baseline = r$R2_nuisance, "Baseline + environment" = r$R2_full); colnames(M2) <- r$response
    graphics::barplot(pmax(M2, 0), beside = TRUE, col = c("grey75", .st_palette[["dif"]]), border = NA, ylim = c(0, max(1e-9, M2, na.rm = TRUE) * 1.15), ylab = "R2 (in sample)")
    graphics::mtext("Derived responses", 3, .3, adj = 0, font = 2, cex = .85) } else graphics::plot.new()
  invisible(list(deviance = dv, derived = x$derived))
}
