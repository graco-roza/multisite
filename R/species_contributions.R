#' Exact species contributions to set-level compositional dissimilarity
#'
#' For each set, partitions total dissimilarity into non-negative species terms.
#' With `type = "incidence"`, the response is one minus shared richness divided
#' by mean site richness. With `type = "abundance"`, counts are first divided by
#' each site's total, and the response is one minus summed minimum relative
#' abundance. With `type = "absolute"`, the response is one minus summed minimum
#' count divided by mean site total. This last response includes variation in
#' total abundance and requires comparable sampling effort. The relative response
#' does not. In every case the species terms sum exactly to the response.
#'
#' @param community Non-negative numeric sites by species matrix.
#' @param idx Integer matrix of site sets, one set per row.
#' @param type One of `"incidence"`, `"abundance"`, or `"absolute"`.
#' @return A list with matrices `similarity` and `dissimilarity` (sets by
#'   species), and vectors `response` and `defined`. Undefined sets have `NA`
#'   contributions and response (all sites in a set have zero total, or any
#'   site has zero total for the relative-abundance response).
#' @export
#'
#' @section Assumptions and limitations:
#'   Row indices must be distinct within a set. Sampled-set averages describe the supplied set distribution unless weighted for the intended target.
#' @references
#'   Hui, C. and McGeoch, M. A. (2014). Zeta diversity as a concept and metric that unifies incidence-based biodiversity patterns. *The American Naturalist* 184, 684–694. \doi{10.1086/678125}.
#' @examples
#' x <- cbind(diatom = c(5, 2, 1, 4, 3, 5), green = c(0, 3, 0, 1, 2, 0),
#'            flagellate = c(2, 0, 3, 0, 1, 2))
#' idx <- sample_sets(nrow(x), 2)
#' head(zeta_species_sets(x, idx, "abundance")$dissimilarity)
zeta_species_sets <- function(community, idx, type = c("incidence", "abundance", "absolute")) {
  type <- match.arg(type)
  community <- .as_abundance(community)
  idx <- .species_indices(idx, nrow(community))
  if (type == "incidence") community <- (community > 0) * 1
  if (type == "abundance") {
    totals <- rowSums(community)
    community <- community / ifelse(totals > 0, totals, 1)
  }
  nr <- nrow(idx)
  ns <- ncol(community)
  sim <- matrix(NA_real_, nr, ns, dimnames = list(NULL, colnames(community)))
  dis <- sim
  for (j in seq_len(nr)) {
    if (type == "abundance" && any(totals[idx[j, ]] == 0)) next
    a <- community[idx[j, ], , drop = FALSE]
    mean_sp <- colMeans(a)
    shared_sp <- apply(a, 2L, min)
    denom <- sum(mean_sp)
    if (denom <= 0) next
    sim[j, ] <- shared_sp / denom
    dis[j, ] <- (mean_sp - shared_sp) / denom
  }
  defined <- rowSums(is.na(dis)) == 0L
  list(similarity = sim, dissimilarity = dis,
       response = rowSums(dis), defined = defined)
}

.species_indices <- function(idx, n) {
  idx <- as.matrix(idx)
  if (!is.numeric(idx) || ncol(idx) < 2L || anyNA(idx) ||
      any(idx != floor(idx)) || any(idx < 1L | idx > n) ||
      any(apply(idx, 1L, anyDuplicated) > 0L)) {
    stop("`idx` must contain distinct, valid integer site indices in each set.")
  }
  idx
}

#' Expected species contributions over uniform site sets
#'
#' Computes the exact expectation over all sets of `k` distinct sites. For
#' incidence, the contribution is marginal occurrence minus the probability
#' of sharing the species. It is in richness units. The expected contribution
#' to richness-normalised incidence dissimilarity is a separate quantity
#' obtained by averaging the set-level ratios from [zeta_species_sets()].
#' For relative abundance the contribution is mean site relative abundance
#' minus the expected minimum relative abundance. Its sum is expected
#' relative-abundance dissimilarity.
#'
#' @param x Non-negative numeric sites by species matrix.
#' @param k Set size, an integer from 1 to the number of sites.
#' @param type `"presence"` for unnormalised incidence or `"relative"` for
#'   relative abundance. Relative abundance requires positive totals at all sites.
#' @return A data frame with species names, marginal means, sharing
#'   probabilities, conditional mean minima (`NA` when no set can share the
#'   species), expected minima and expected dissimilarity contributions.
#' @noRd
#'
#' @section Assumptions and limitations:
#'   The expectation is over the observed sites as a finite population. Unequal site weights and detectability corrections require a different estimand.
#' @references
#'   Hui, C. and McGeoch, M. A. (2014). Zeta diversity as a concept and metric that unifies incidence-based biodiversity patterns. *The American Naturalist* 184, 684–694. \doi{10.1086/678125}.
#' @examples
#' x <- cbind(diatom = c(5, 2, 1, 4, 3, 5), green = c(0, 3, 0, 1, 2, 0),
#'            flagellate = c(2, 0, 3, 0, 1, 2))
#' .zeta_species_expected(x, 3, "relative")
.zeta_species_expected <- function(x, k, type = c("presence", "relative")) {
  type <- match.arg(type)
  x <- .as_abundance(x)
  n <- nrow(x)
  if (length(k) != 1L || !is.numeric(k) || !is.finite(k) || k != floor(k) || k < 1 || k > n) {
    stop("`order` must be an integer between 1 and the number of sites.")
  }
  if (!ncol(x)) stop("`community` must contain at least one species.")
  occupied <- colSums(x > 0)
  P <- .species_zeta_presence(x, k)
  if (type == "presence") {
    marginal <- occupied / n
    conditional <- ifelse(occupied >= k, 1, NA_real_)
    minimum <- P
  } else {
    totals <- rowSums(x)
    if (any(totals == 0)) stop("Relative abundance requires positive totals at all sites.")
    q <- x / totals
    marginal <- colMeans(q)
    conditional <- vapply(seq_len(ncol(q)), function(s) {
      o <- occupied[s]
      if (o < k) return(NA_real_)
      v <- sort(q[x[, s] > 0, s])
      j <- seq_len(o - k + 1L)
      sum(v[j] * exp(lchoose(o - j, k - 1L) - lchoose(o, k)))
    }, numeric(1))
    minimum <- P * replace(conditional, is.na(conditional), 0)
  }
  data.frame(species = if (is.null(colnames(x))) seq_len(ncol(x)) else colnames(x),
             marginal_mean = marginal, sharing_probability = P,
             conditional_minimum = conditional, expected_minimum = minimum,
             dissimilarity = if (k == 1) 0 else pmax(marginal - minimum, 0),
             row.names = NULL)
}
