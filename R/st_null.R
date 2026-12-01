#' Null models for the change in dissimilarity
#'
#' Puts the observed homogenisation and differentiation next to what two null models give, so that the net change, the gross change and the cancellation can be read against a reference. Both nulls redraw the
#' communities, keep the combinations of sites and dates of the `st_transitions` object, and rerun the exact decomposition (and, optionally, the environmental model) on every draw. They give an
#' envelope (mean and 2.5% and 97.5% quantiles of the draws), not a test.
#'
#' * `"permute_dates"` (direction): within each site the communities are shuffled among its dates. The real samples and the real differences among sites are kept, the temporal order is removed (the environment keeps its original date).
#'   It answers: what do the net change, its dependence on the time lag, and the environmental contributions look like when the order of the dates carries no information?
#' * `"stationary"` (sampling noise floor, incidence only): each site's species frequencies (the share of its dates in which the species is present) are held constant and every community is redrawn independently from them.
#'   The gross change that remains is what sampling variability alone produces. Because the site frequencies contain whatever real change there was, this null leans conservative.
#'
#' With many dates, build the transitions with all pairs of dates (`interval = ` all the lags) so that the lag dependence is part of what is compared.
#'
#' @param x An `st_transitions` object (incidence, or abundance for `"permute_dates"`).
#' @param type `"permute_dates"` or `"stationary"`.
#' @param B Number of draws.
#' @param formula Optional formula for [st_change_model()]. If given, the model is refitted on every draw and the deviance explained by the environment, the gross environmental contribution and the share of it that cancels are compared as well
#'   (this can be slow for large problems).
#' @param seed Random seed.
#' @param cores Number of cores (forked processes; 1 on Windows).
#' @return An object of class `st_null` with `observed` (one row), `draws` (one row per draw) and `envelope` (null mean, 2.5% and 97.5% quantiles and the observed value for every quantity).
#'   The quantities are `H`, `F`, `N`, `A`, `K`, `C` (overall), the slopes of `N`, `A` and `C` on the time lag across pairs of dates, `N[<name>]`, `A[<name>]` and `C[<name>]` for each metacommunity when there are 2 to 12,
#'   and, with a formula, `D2_env`, `G_env`, `prop_cancel` and `G_env_share_of_A`.
#' @seealso [st_transitions()], [st_decompose()], [st_change_model()]
#' @examples
#' \dontrun{
#' tr <- st_transitions(st_example$community, st_example$predictors, st_example$space, time = "year", interval = c(1, 2, 3, 5, 10))
#' nu <- st_null(tr, "permute_dates", B = 100); nu; plot(nu)
#' }
#' @md
#' @export
st_null <- function(x, type = c("permute_dates", "stationary"), B = 100L, formula = NULL, seed = 1L, cores = 1L) {
  stopifnot(inherits(x, "st_transitions")); type <- match.arg(type)
  if (type == "stationary" && x$metric != "incidence") stop("The stationary null is defined for incidence.")
  summarise <- function(tr) .st_null_summary(tr, formula)
  obs <- summarise(x)
  draw <- function(b) { set.seed(seed + b); summarise(.st_null_transitions(x, type)) }
  one <- if (cores > 1L && .Platform$OS.type != "Windows") parallel::mclapply(seq_len(B), draw, mc.cores = cores) else lapply(seq_len(B), draw)
  bad <- vapply(one, function(z) inherits(z, "try-error") || is.null(z), TRUE); if (all(bad)) stop("Every draw failed.")
  draws <- do.call(rbind, one[!bad]); rownames(draws) <- NULL
  env <- do.call(rbind, lapply(names(obs), function(q) { v <- draws[[q]]; v <- v[is.finite(v)]
    data.frame(quantity = q, observed = obs[[q]], null_mean = mean(v), null_lower = stats::quantile(v, .025, names = FALSE), null_upper = stats::quantile(v, .975, names = FALSE), position = mean(v <= obs[[q]]), inside = obs[[q]] >= stats::quantile(v, .025, names = FALSE) && obs[[q]] <= stats::quantile(v, .975, names = FALSE)) }))
  structure(list(observed = obs, draws = draws, envelope = env, type = type, B = sum(!bad)), class = "st_null")
}

#' @rdname st_null
#' @param ... Unused.
#' @export
print.st_null <- function(x, ...) {
  cat("st_null: ", x$type, " null, ", x$B, " draws. Observed against the null envelope (2.5% to 97.5%)\n", sep = ""); e <- x$envelope; e$observed <- signif(e$observed, 3); e$null_mean <- signif(e$null_mean, 3); e$null_lower <- signif(e$null_lower, 3); e$null_upper <- signif(e$null_upper, 3); e$position <- round(e$position, 2)
  print(e, row.names = FALSE); invisible(x)
}

#' @rdname st_null
#' @param quantities Which quantities to draw (default the overall `N`, `A`, `C` and the lag slopes of `N` and `A`).
#' @export
plot.st_null <- function(x, quantities = c("N", "A", "C", "N_lag_slope", "A_lag_slope"), ...) {
  q <- intersect(quantities, names(x$draws)); op <- graphics::par(mfrow = c(1, length(q)), mar = c(4, 3.4, 2, .8), mgp = c(2.2, .7, 0)); on.exit(graphics::par(op))
  for (k in q) { v <- x$draws[[k]]; v <- v[is.finite(v)]; o <- x$observed[[k]]; xr <- range(c(v, o)); xr <- xr + c(-.05, .05) * diff(xr + c(0, 1e-12))
    graphics::hist(v, breaks = 20, col = "#A9C7D6", border = "white", main = k, xlab = if (x$type == "permute_dates") "dates permuted within sites" else "stationary redraws", xlim = xr)
    graphics::abline(v = o, col = "#9A4D24", lwd = 2.4); graphics::abline(v = stats::quantile(v, c(.025, .975)), lty = 2, col = "grey40") }
  invisible(x)
}

# ---- internals ----
# One null draw of the transitions object: new community matrix(es), same combinations, decomposition recomputed.
.st_null_transitions <- function(tr, type) {
  p <- tr$p; site <- p$records$site; idx <- split(seq_along(site), site); x <- p$x + 0; a <- p$a; xn <- x; an <- a
  if (type == "permute_dates") {
    for (i in idx) if (length(i) > 1L) { s <- sample(i); xn[i, ] <- x[s, , drop = FALSE]; if (!is.null(a)) an[i, ] <- a[s, , drop = FALSE] }
  } else {
    for (i in idx) if (length(i) > 1L) { f <- colMeans(x[i, , drop = FALSE]); for (r in i) { v <- stats::rbinom(ncol(x), 1L, f); k <- 0L; while (!any(v) && k < 20L) { v <- stats::rbinom(ncol(x), 1L, f); k <- k + 1L }; xn[r, ] <- if (any(v)) v else x[r, ] } }
  }
  p$x <- xn > 0; if (!is.null(a)) p$a <- an
  M <- if (tr$metric == "incidence") xn else p$a
  acc <- .zst_account(M, tr$a, tr$b, tr$metric); phi <- acc$four; colnames(phi) <- c("LH", "LD", "GH", "GD"); cnt <- acc$taxa; colnames(cnt) <- c("LH", "LD", "GH", "GD")
  tr$p <- p; tr$endpoints <- acc$endpoint; tr$phi <- phi; tr$counts <- cnt; tr
}
# Overall quantities of one transitions object: decomposition, lag slopes, and optionally the environmental model.
.st_null_summary <- function(tr, formula = NULL) {
  d <- st_decompose(tr); o <- if (!is.null(d$overall)) d$overall else d$metacommunity; ct <- d$contrasts; ok <- is.finite(ct$N) & is.finite(ct$lag)
  sl <- function(y) if (sum(ok) >= 3L && stats::sd(ct$lag[ok]) > 0) unname(stats::coef(stats::lm(y[ok] ~ ct$lag[ok]))[2]) else NA_real_
  out <- c(H = o$H, F = o$F, N = o$N, A = o$A, K = o$K, C = o$C, N_lag_slope = sl(ct$N), A_lag_slope = sl(ct$A), C_lag_slope = sl(ct$C))
  mm <- d$metacommunity; if (nrow(mm) > 1L && nrow(mm) <= 12L) out <- c(out, stats::setNames(mm$N, paste0("N[", mm$metacommunity, "]")), stats::setNames(mm$A, paste0("A[", mm$metacommunity, "]")), stats::setNames(mm$C, paste0("C[", mm$metacommunity, "]")))
  if (!is.null(formula)) { m <- try(suppressWarnings(st_change_model(formula, tr)), silent = TRUE)
    if (!inherits(m, "try-error")) { cc <- try(st_contributions(m), silent = TRUE); top <- if (inherits(cc, "try-error")) NULL else cc$compensation[cc$compensation$level %in% c("overall", "metacommunity"), ]
      out <- c(out, D2_env = mean(m$deviance$D2_env), R2_env_A = m$derived$dR2_env[m$derived$response == "A"], if (!is.null(top)) c(G_env = top$G_env[1], prop_cancel = top$prop_total[1], G_env_share_of_A = top$G_env[1] / top$observed_A[1])) } }
  data.frame(t(out), check.names = FALSE)
}
