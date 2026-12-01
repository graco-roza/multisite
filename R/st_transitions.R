#' Compare the same communities at two dates and account for the change
#'
#' Step 1 of the change workflow `st_transitions()` -> [st_decompose()] / [st_change_model()] -> [st_response()] / [st_contributions()]. For each pair of dates, the sites sampled at
#' both dates are combined in sets of `q` sites (`q = 2`: pairs of sites), and the **same** sites are compared at the two dates. The change in their dissimilarity,
#' `D(date 2) - D(date 1)`, is split **exactly** into four non-overlapping parts:
#'
#' * `LH` (loss, homogenising, <= 0): species lost that were making the sites different.
#' * `LD` (loss, differentiating, >= 0): species lost that were shared.
#' * `GH` (gain, homogenising, <= 0): species gained that make the sites more alike.
#' * `GD` (gain, differentiating, >= 0): species gained that make the sites different.
#'
#' so that `LH + LD + GH + GD = D2 - D1`. Gains and losses are changes in the sampled community, not confirmed colonisations or extinctions. Derived quantities are in [st_decompose()].
#'
#' @inheritParams st_combinations
#' @param community Data frame, one row per site and date: `site`, `time`, then one column per species (presence/absence or abundances).
#'   A site-date that was not sampled must be **absent** from the table, not a row of zeros: an unsampled site is not an empty community.
#' @param interval Which pairs of dates to compare.
#'   * `"adjacent"` (default): consecutive recorded dates, i.e. the original survey intervals; nothing is interpolated.
#'   * a number or vector of numbers: all pairs of dates exactly that far apart (for example `1`, or `c(5, 10)`).
#'   * `"longest"`: the single pair of dates with the longest elapsed time that still has at least `min_sites` sites sampled at both dates.
#'
#'   Contrasts (pairs of dates) are weighted equally in the model. Fit one interval per model (for example annual, five-year and ten-year separately) unless you want the lag to be a covariate.
#' @param metric `"incidence"` (default, presence/absence), or for abundance data `"relative"` (each community closed to proportions) or `"absolute"` (raw counts).
#' @param metacommunity Optional: the metacommunity each site belongs to, as the name of a column of `community` (constant within a site) or a vector named by site. Combinations of sites are then formed
#'   **only within a metacommunity**, and the dates compared are those recorded within it (for `interval = "adjacent"`, its own consecutive survey dates). Use it for original region or basin boundaries.
#'   The model then weights every metacommunity equally, every pair of dates within it equally, and every combination within a pair of dates equally.
#' @param min_sites Minimum number of sites sampled at both dates for `interval = "longest"`.
#' @param budget Maximum number of site combinations per pair of dates. A random, reproducible subset is drawn when more are possible; all are used otherwise.
#' @return An object of class `st_transitions` with the observed communities (`p`), the combinations at both dates (`a`, `b`), `rows` (pair of dates, elapsed time), `endpoints`
#'   (dissimilarity at each date), `phi` (the four signed components) and the number of species behind each component (`counts`).
#' @seealso [st_decompose()], [st_change_model()]
#' @examples
#' \dontrun{
#' tr <- st_transitions(st_example$community, st_example$predictors, st_example$space, time = "year", interval = 5)
#' tr
#' st_decompose(tr)$metacommunity
#' }
#' @md
#' @export
st_transitions <- function(community, predictors = NULL, space = NULL, space.type = "lonlat", metacommunity = NULL, interval = "adjacent", q = 2L, budget = 300L,
                           metric = c("incidence", "relative", "absolute"), min_sites = max(q, 4L), site = "site", time = "time", seed = 8L) {
  metric <- match.arg(metric); q <- as.integer(q)
  if (length(q) != 1L || is.na(q) || q < 2L) stop("`q` must be an integer of at least 2.")
  if (!(is.numeric(interval) && all(interval > 0)) && !(length(interval) == 1L && interval %in% c("adjacent", "longest"))) stop("`interval` must be \"adjacent\", \"longest\" or positive lag(s).")
  p <- .st_input(community, predictors, site, time, metric != "incidence", metacommunity)$p
  tm <- p$times; nt <- length(tm); if (nt < 2L) stop("At least two dates are needed.")
  site_group <- if (is.null(metacommunity)) setNames(rep("all", length(p$sites)), p$sites) else tapply(p$records$meta, p$records$site, `[`, 1)[p$sites]
  groups <- unique(as.character(site_group)); a <- b <- list(); rows <- list(); eligible <- numeric(); k <- 0L
  for (g in groups) {
    gs <- which(site_group == g); tg <- which(vapply(seq_len(nt), function(i) any(!is.na(p$index[gs, i])), TRUE)); if (length(tg) < 2L) next
    matched <- function(i, j) gs[!is.na(p$index[gs, i]) & !is.na(p$index[gs, j])]
    pairs <- if (is.numeric(interval)) {
      z <- t(utils::combn(tg, 2)); z[vapply(seq_len(nrow(z)), function(r) any(abs((tm[z[r, 2]] - tm[z[r, 1]]) - interval) <= 1e-8 * pmax(1, interval)), TRUE), , drop = FALSE]
    } else if (interval == "adjacent") cbind(head(tg, -1L), tail(tg, -1L))
    else {
      z <- t(utils::combn(tg, 2)); m <- vapply(seq_len(nrow(z)), function(r) length(matched(z[r, 1], z[r, 2])), 0L); z <- z[m >= min_sites, , drop = FALSE]; m <- m[m >= min_sites]
      if (!nrow(z)) z else { el <- tm[z[, 2]] - tm[z[, 1]]; z[order(-el, -m)[1], , drop = FALSE] }
    }
    for (r in seq_len(nrow(pairs))) {
      s <- matched(pairs[r, 1], pairs[r, 2]); if (length(s) < q) next
      k <- k + 1L; sets <- .zst_seeded(seed + 1009L * k, .st_sets(length(s), q, budget)); sites <- matrix(s[sets], ncol = q)
      a[[k]] <- matrix(p$index[, pairs[r, 1]][sites], ncol = q); b[[k]] <- matrix(p$index[, pairs[r, 2]][sites], ncol = q)
      rows[[k]] <- data.frame(metacommunity = g, period = k, initial = tm[pairs[r, 1]], final = tm[pairs[r, 2]], lag = tm[pairs[r, 2]] - tm[pairs[r, 1]], n = nrow(sites)); eligible <- c(eligible, choose(length(s), q))
    }
  }
  if (!length(a)) stop("No pair of dates has at least ", q, " sites sampled at both dates", if (!is.null(metacommunity)) " within a metacommunity", ".")
  rows <- do.call(rbind, rows); rows <- rows[rep(seq_len(nrow(rows)), rows$n), ]; rows$n <- NULL; rownames(rows) <- NULL
  A <- do.call(rbind, a); B <- do.call(rbind, b)
  x <- if (metric == "incidence") p$x + 0 else p$a
  acc <- .zst_account(x, A, B, metric)
  phi <- acc$four; colnames(phi) <- c("LH", "LD", "GH", "GD"); counts <- acc$taxa; colnames(counts) <- c("LH", "LD", "GH", "GD")
  structure(list(p = p, a = A, b = B, rows = rows, endpoints = acc$endpoint, phi = phi, counts = counts, metric = metric, q = q, interval = interval, eligible = eligible,
                 space = .st_space_check(space, space.type, p$sites), weight_group = rows$period, metacommunity = rows$metacommunity, call = match.call()), class = "st_transitions")
}

# Uniform random q-subsets of n items without replacement (all of them, shuffled, when few; distinct draws when many).
.st_sets <- function(n, q, budget) {
  total <- choose(n, q)
  if (total <= 1e5) { s <- utils::combn(n, q); return(t(s[, sample.int(total, min(total, budget)), drop = FALSE])) }
  if (!is.finite(budget)) stop("Use a finite budget for large combination spaces.")
  z <- matrix(integer(), 0, q)
  while (nrow(z) < budget) { m <- max(2L, budget - nrow(z)); z <- unique(rbind(z, t(replicate(m, sort(sample.int(n, q)))))) }
  z[seq_len(budget), , drop = FALSE]
}

# Exact accounting for aligned combinations at two dates (rows of `before` and `after` index communities of x).
.zst_account <- function(x, before, after, metric) {
  if (!identical(dim(before), dim(after)) || ncol(before) < 2L || !nrow(before) || any(apply(before, 1, anyDuplicated) > 0) || any(apply(after, 1, anyDuplicated) > 0))
    stop("Use aligned matrices of distinct, observed community indices.")
  storage.mode(before) <- storage.mode(after) <- "integer"
  empty <- rowSums(x) == 0
  if (metric == "relative") x <- x / ifelse(empty, 1, rowSums(x))
  z <- zst_account_cpp(x, before, after, metric != "incidence")
  colnames(z$endpoint) <- c("D0", "D1", "Z0", "Z1", "alpha0", "alpha1", "T0", "T1", "N0", "N1")
  z
}

#' @rdname st_transitions
#' @param x An `st_transitions` object.
#' @param ... Unused.
#' @export
print.st_transitions <- function(x, ...) {
  cat("st_transitions: q =", x$q, "|", x$metric, "|", length(unique(x$rows$metacommunity)), "metacommunity(ies) |", length(unique(x$rows$period)), "pair(s) of dates |", nrow(x$a), "combinations |", length(x$p$sites), "sites,", ncol(x$p$env), "predictors\n")
  g <- stats::aggregate(period ~ metacommunity + initial + final + lag, x$rows, length); names(g)[5] <- "combinations"; print(utils::head(g, 12), row.names = FALSE); if (nrow(g) > 12) cat("... ", nrow(g) - 12, " more pairs of dates\n", sep = ""); invisible(x)
}

#' Homogenisation and differentiation from the four-part accounting
#'
#' Turns the four components of an [st_transitions()] object into the quantities used to describe regional change.
#' With `H = |LH| + |GH|` (homogenisation) and `F = LD + GD` (differentiation): `N = F - H` is the **net** change (negative: homogenisation, positive: differentiation, equal to `D2 - D1`),
#' `A = F + H` the **gross** change, `K = A - |N|` the part of the gross change that cancels out, and `C = K / A` the proportion that cancels (`NA` when `A = 0`).
#'
#' They are reported for every combination, for every pair of dates (the mean over its combinations; `K` and `C` are recomputed from the means), for each metacommunity
#' (the equal-weight mean over its pairs of dates), and, with several metacommunities, overall (the equal-weight mean over metacommunities). Differences between the levels separate cancellation within combinations from cancellation among combinations and among pairs of dates.
#'
#' @param transitions An `st_transitions` object.
#' @return An object of class `st_decomposition`: a list of data frames `combinations`, `contrasts` (one row per pair of dates), `metacommunity` (one row per metacommunity) and, when there are several, `overall`. `plot()` draws the trajectories (see [plot.st_decomposition()]).
#' @seealso [st_transitions()]
#' @md
#' @export
st_decompose <- function(transitions) {
  stopifnot(inherits(transitions, "st_transitions"))
  derive <- function(d) { d$H <- -(d$LH + d$GH); d$F <- d$LD + d$GD; d$N <- d$F - d$H; d$A <- d$F + d$H; d$K <- d$A - abs(d$N); d$C <- ifelse(d$A > 1e-12, d$K / d$A, NA_real_); d }
  comb <- derive(data.frame(transitions$rows, D0 = transitions$endpoints[, "D0"], D1 = transitions$endpoints[, "D1"], as.data.frame(transitions$phi), shared0 = transitions$endpoints[, "Z0"]))
  comps <- c("LH", "LD", "GH", "GD", "D0", "D1")
  con <- stats::aggregate(comb[comps], comb[c("metacommunity", "period", "initial", "final", "lag")], mean, na.rm = TRUE); con <- con[order(con$period), ]; con$combinations <- as.vector(table(comb$period)[as.character(con$period)])
  con$zero_sharing <- as.vector(tapply(comb$shared0 == 0, comb$period, mean, na.rm = TRUE)[as.character(con$period)]); con <- derive(con); rownames(con) <- NULL
  meta <- do.call(rbind, lapply(unique(con$metacommunity), function(g) { k <- con[con$metacommunity == g, ]
    m <- derive(data.frame(metacommunity = g, as.list(colMeans(k[comps], na.rm = TRUE)))); m$contrasts <- nrow(k); m$combinations <- sum(k$combinations); m$lag <- mean(k$lag); m }))
  out <- list(combinations = comb, contrasts = con, metacommunity = meta)
  if (nrow(meta) > 1L) { o <- derive(as.data.frame(as.list(colMeans(meta[comps], na.rm = TRUE)))); o$metacommunities <- nrow(meta); o$contrasts <- sum(meta$contrasts); o$combinations <- sum(meta$combinations); out$overall <- o }
  structure(out, class = "st_decomposition")
}
