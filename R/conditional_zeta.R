.zeta_order_integer <- function(k, n, minimum = 1L) {
  if (length(k) != 1L || !is.numeric(k) || !is.finite(k) ||
      k != floor(k) || k < minimum || k > n) {
    stop("Each zeta order must be a single integer between ", minimum, " and the number of sites.",
         call. = FALSE)
  }
  as.integer(k)
}

.conditional_community <- function(x, relative = FALSE) {
  x <- .as_abundance(x)
  if (!nrow(x) || !ncol(x) || any(!is.finite(x))) {
    stop("Supply a finite matrix with at least one site and one species.")
  }
  if (relative) {
    totals <- rowSums(x)
    if (any(!is.finite(totals) | totals <= 0)) {
      stop("Relative abundance requires positive finite site totals.")
    }
    x <- x / totals
  }
  x
}

#' Exact conditional shared composition
#'
#' Expectations over uniform sets of distinct sites, conditional on a
#' specified set of sites being included. The relative-abundance calculation
#' adds threshold increments of within-site species proportions. Site and
#' pair expectations use cumulative threshold lookups.
#'
#' @param community Numeric sites by species matrix.
#' @param order Number of sites in a set.
#' @param type Incidence shared richness or shared relative abundance.
#' @param include Optional integer vector of forced site indices, or a list
#'   of such vectors. A zero-length vector refers to the unconditional mean.
#' @param pairs Return the symmetric matrix for conditioning on pairs of
#'   distinct sites. Requires `k >= 2` and uses quadratic output memory.
#' @return A list with `mean`, `site`, optional `pair` (diagonal `NA`),
#'   and `forced` (one entry per requested subset).
#' @export
#'
#' @section Assumptions and limitations:
#'   Conditioning sites are selected from the observed community. Relative abundance requires positive row totals. Expectations apply to uniform sampling over the remaining sites.
#' @references
#'   Hui, C. and McGeoch, M. A. (2014). *The American Naturalist* 184, 684–694. \doi{10.1086/678125}. Legendre, P. and De Cáceres, M. (2013). *Ecology Letters* 16, 951–963. \doi{10.1111/ele.12141}.
#' @examples
#' x <- cbind(diatom = c(5, 2, 1, 4, 3, 5), green = c(0, 3, 0, 1, 2, 0),
#'            flagellate = c(2, 0, 3, 0, 1, 2))
#' zeta_conditional(x, 3, "abundance", include = c(1, 2))
zeta_conditional <- function(community, order, type = c("incidence", "abundance"), include = NULL, pairs = FALSE) {
  type <- match.arg(type)
  community <- .conditional_community(community, type == "abundance")
  n <- nrow(community)
  order <- .zeta_order_integer(order, n, if (isTRUE(pairs)) 2L else 1L)
  if (is.null(include)) include <- list()
  if (!is.list(include)) include <- list(include)
  a <- lapply(include, function(i) {
    if (length(i) && (!is.numeric(i) || anyNA(i) || anyDuplicated(i) ||
                      any(i < 1 | i > n | i != floor(i)) || length(i) > order)) {
      stop("Each forced subset must contain at most `order` distinct valid site indices.")
    }
    as.integer(i)
  })
  out <- conditional_zeta_cpp(community, order, type == "abundance", isTRUE(pairs), a)
  names(out$site) <- rownames(community)
  names(out$forced) <- names(include)
  if (isTRUE(pairs)) dimnames(out$pair) <- list(rownames(community), rownames(community)) else out$pair <- NULL
  out
}

.mean_richness_given <- function(richness, k, sites) {
  a <- length(sites)
  n <- length(richness)
  if (a == n) return(mean(richness))
  forced <- sum(richness[sites])
  (forced + (k - a) / (n - a) * (sum(richness) - forced)) / k
}

#' Conditional expected dissimilarity
#'
#' Uses exact relative-abundance or unnormalised incidence dissimilarity.
#' The latter is mean site richness minus shared richness.
#'
#' @inheritParams zeta_conditional
#' @return The same structure as [zeta_conditional()], with expected
#'   dissimilarities in place of expected shared composition and a
#'   `shared` element containing the original zeta expectations.
#' @export
#'
#' @section Assumptions and limitations:
#'   Conditioning sites are selected from the observed community. The incidence response is in richness units. Relative abundance requires positive row totals.
#' @references
#'   Hui, C. and McGeoch, M. A. (2014). *The American Naturalist* 184, 684–694. \doi{10.1086/678125}. Legendre, P. and De Cáceres, M. (2013). *Ecology Letters* 16, 951–963. \doi{10.1111/ele.12141}.
#' @examples
#' x <- cbind(diatom = c(5, 2, 1, 4, 3, 5), green = c(0, 3, 0, 1, 2, 0),
#'            flagellate = c(2, 0, 3, 0, 1, 2))
#' zeta_conditional_dissimilarity(x, 3, "abundance")
zeta_conditional_dissimilarity <- function(community, order, type = c("incidence", "abundance"),
                                           include = NULL, pairs = FALSE) {
  type <- match.arg(type)
  community <- .conditional_community(community)
  shared <- zeta_conditional(community, order, type, include, pairs)
  out <- shared
  if (type == "abundance") {
    for (term in names(shared)) out[[term]] <- pmax(1 - shared[[term]], 0)
  } else {
    r <- rowSums(community > 0)
    n <- length(r)
    out$mean <- mean(r) - shared$mean
    out$site <- (r + (order - 1) * (sum(r) - r) / max(1, n - 1)) / order - shared$site
    if (isTRUE(pairs)) {
      sums <- outer(r, r, "+")
      out$pair <- (sums + (order - 2) * (sum(r) - sums) / max(1, n - 2)) / order - shared$pair
    }
    if (length(shared$forced)) {
      if (!is.list(include)) include <- list(include)
      out$forced <- vapply(include, function(i) .mean_richness_given(r, order, i), numeric(1L)) - shared$forced
    }
    for (j in names(out)) out[[j]] <- pmax(out[[j]], 0)
  }
  out$shared <- shared
  out
}

.conditional_sample_mean <- function(idx, values, w, n) {
  values <- as.matrix(values)
  if (!any(w > 0)) return(matrix(NA_real_, n, ncol(values)))
  w <- w / max(w)
  sums <- .inclusion_sums(idx, cbind(w, w * values), n)
  out <- sums[, -1L, drop = FALSE] / pmax(sums[, 1L], .Machine$double.xmin)
  out[sums[, 1L] == 0, ] <- NA_real_
  out
}

.lczd_summary <- function(site, k, shared, dissimilarity, overall) {
  total <- sum(dissimilarity)
  tol <- 64 * .Machine$double.eps * length(site)
  if (is.finite(total) && total <= tol) {
    dissimilarity[abs(dissimilarity) <= tol] <- 0
    total <- sum(dissimilarity)
  }
  lc <- if (is.finite(total) && total > 0) dissimilarity / total else rep(NA_real_, length(site))
  data.frame(site = site, order = k, expected_shared = shared,
             expected_dissimilarity = dissimilarity, LCZD = lc,
             relative_distinctiveness = length(site) * lc,
             centred_distinctiveness = dissimilarity - overall,
             rank = rank(-dissimilarity, na.last = "keep"), row.names = NULL)
}

#' Local contributions to zeta dissimilarity
#'
#' The exact versions are relative-abundance dissimilarity and
#' unnormalised incidence dissimilarity. Richness-normalised incidence
#' averages set-level ratios within each site using a supplied sample.
#' Its centred values use the sample mean from the same proposal.
#'
#' @param x Numeric sites by species matrix.
#' @param k One or more distinct orders. The sampled version uses one order.
#' @param type Response type.
#' @param idx Optional matrix of sampled sets for richness-normalised incidence.
#' @param sampling_weights Optional target-to-proposal ratios for `idx`.
#' @return One row per site and order, including the descending rank
#'   (averaged ties). LCZD is undefined for a zero total or missing conditional
#'   estimates. In the exact version each site's expected dissimilarity is the
#'   mean over all sets containing it.
#' @noRd
#'
#' @section Assumptions and limitations:
#'   If D_i is the expected dissimilarity conditional on site i, LCZD is D_i / sum_j D_j. The centred column subtracts the overall expected dissimilarity. In the sampled richness-normalised case, sparse site coverage can make local estimates undefined.
#' @references
#'   Hui, C. and McGeoch, M. A. (2014). *The American Naturalist* 184, 684–694. \doi{10.1086/678125}. Legendre, P. and De Cáceres, M. (2013). *Ecology Letters* 16, 951–963. \doi{10.1111/ele.12141}.
#' @examples
#' x <- cbind(diatom = c(5, 2, 1, 4, 3, 5), green = c(0, 3, 0, 1, 2, 0),
#'            flagellate = c(2, 0, 3, 0, 1, 2))
#' .lczd(x, 2:3)
# Internal estimators call relative abundance "relative".
.shared_type <- function(type) if (type == "relative") "abundance" else type

.lczd <- function(x, k, type = c("relative", "incidence", "normalised"),
                      idx = NULL, sampling_weights = NULL) {
  type <- match.arg(type)
  x <- .conditional_community(x)
  n <- nrow(x)
  if (!length(k) || anyDuplicated(k)) stop("Provide distinct orders.")
  site <- if (is.null(rownames(x))) seq_len(n) else rownames(x)
  if (type != "normalised") {
    if (!is.null(idx) || !is.null(sampling_weights)) stop("Sample arguments are used only with normalised incidence.")
    return(do.call(rbind, lapply(k, function(order) {
      z <- zeta_conditional_dissimilarity(x, order, .shared_type(type))
      .lczd_summary(site, order, z$shared$site, z$site, z$mean)
    })))
  }
  k <- .zeta_order_integer(k, n, 2L)
  idx <- .species_indices(idx, n)
  if (ncol(idx) != k) stop("The number of columns in `idx` must equal `k`.")
  w <- .model_weights(nrow(idx), sampling_weights = sampling_weights)
  z <- zeta_sets(x, idx, abundance = FALSE)
  ok <- is.finite(z$total) & w > 0
  if (!any(ok)) stop("No sampled sets have defined normalised incidence dissimilarity.")
  vals <- .conditional_sample_mean(idx[ok, , drop = FALSE],
                                  cbind(z$shared[ok], 1 - z$total[ok]), w[ok], n)
  .lczd_summary(site, k, vals[, 1L], vals[, 2L],
                stats::weighted.mean(1 - z$total[ok], w[ok]))
}
