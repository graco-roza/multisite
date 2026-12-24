#' Dominance matrix
#'
#' Converts an abundance matrix into a presence-absence matrix of local
#' dominance: in each site, the smallest set of species whose cumulative relative
#' abundance reaches `p` is marked as dominant. Zeta diversity of this matrix is
#' the zeta diversity of dominance (species that are locally dominant in all
#' sites of a set).
#'
#' @param community Numeric sites x species abundance matrix.
#' @param p Cumulative share of the abundance of a site that defines dominance (0 < p <= 1).
#' @return Integer sites x species matrix of 0/1.
#' @export
#' @examples
#' set.seed(1)
#' x <- matrix(rpois(60, 3), 10, 6)
#' zeta_dominance_matrix(x, 0.8)
#'
#' @section Assumptions and limitations:
#'   Dominance is a within-site numerical abundance threshold. Ties at the cutoff follow column order. Occupancy counts all positive occurrences across sites.
#' @references
#'   Hui, C. and McGeoch, M. A. (2014). Zeta diversity as a concept and metric that unifies incidence-based biodiversity patterns. *The American Naturalist* 184, 684–694. \doi{10.1086/678125}.
zeta_dominance_matrix <- function(community, p = 0.8) {
  community <- .as_abundance(community)
  if (p <= 0 || p > 1) stop("`p` must be in (0, 1].")
  D <- matrix(0L, nrow(community), ncol(community), dimnames = dimnames(community))
  for (i in seq_len(nrow(community))) {
    v <- community[i, ]
    tot <- sum(v)
    if (tot <= 0) next
    o <- order(-v)
    cs <- cumsum(v[o]) / tot
    m <- which(cs >= p - 1e-12)[1]
    D[i, o[seq_len(m)]] <- 1L
  }
  D
}

#' Exact species weights at a zeta order
#'
#' The share of each species in the zeta diversity of order `order`. For presence-absence
#' data a species with occupancy `o` contributes `choose(o, k)` shared sets, so species
#' with occupancy below `order` have zero weight and raising `order` removes species in increasing
#' order of occupancy. For abundance data the weight is the expected minimum relative
#' abundance over all sets of `order` sites, computed exactly from the sorted abundances.
#'
#' @param community Numeric sites x species matrix (presence-absence or abundance).
#' @param order Zeta order (integer >= 1).
#' @param type `"incidence"` (default) or `"abundance"`, which uses relative abundances within sites
#'   (the multi-site Czekanowski definition).
#' @return Numeric vector of species weights summing to one (zero vector if no species is shared).
#' @export
#' @examples
#' set.seed(1)
#' x <- matrix(rpois(200, 1), 20, 10)
#' zeta_weights(x, 3)
#' zeta_weights(x, 3, type = "abundance")
#'
#' @section Assumptions and limitations:
#'   Weights are relative within the chosen order and representation. When no species is shared, all contributions are zero and there is no informative ranking.
#' @references
#'   Hui, C. and McGeoch, M. A. (2014). Zeta diversity as a concept and metric that unifies incidence-based biodiversity patterns. *The American Naturalist* 184, 684–694. \doi{10.1086/678125}.
zeta_weights <- function(community, order, type = c("incidence", "abundance")) {
  community <- .as_abundance(community)
  n <- nrow(community)
  if (order < 1 || order > n) stop("`order` must be between 1 and the number of sites.")
  type <- match.arg(type)
  v <- if (type == "abundance") .species_zeta_abundance(community, order) else .species_zeta_presence(community, order)
  s <- sum(v)
  if (s <= 0) return(rep(0, length(v)))
  v / s
}

# per-species contribution to zeta of order k, presence-absence
.species_zeta_presence <- function(x, k) {
  n <- nrow(x)
  o <- colSums(x > 0)
  l <- lchoose(o, k) - lchoose(n, k)
  l[!is.finite(l)] <- -Inf
  exp(l)
}

# per-species contribution to zeta of order k, abundance: expected minimum relative abundance
.species_zeta_abundance <- function(x, k) {
  n <- nrow(x)
  rs <- rowSums(x)
  if (any(rs == 0)) stop("Relative-abundance zeta is undefined for sites with zero total abundance; remove or separately analyse empty sites.")
  Q <- x / rs
  Qs <- apply(Q, 2, sort, decreasing = FALSE)
  if (is.null(dim(Qs))) Qs <- matrix(Qs, nrow = n)
  j <- seq_len(n - k + 1)
  w <- exp(lchoose(n - j, k - 1) - lchoose(n, k))
  colSums(Qs[j, , drop = FALSE] * w)
}

#' Zeta diversity curve and retention rate
#'
#' Mean number of species (or mean summed minimum relative abundance, or mean number
#' of locally dominant species) shared by `k` sites, for `k = 1, ..., kmax`, computed exactly,
#' and the retention rate `zeta_k / zeta_(k-1)`.
#'
#' @param x Numeric sites x species matrix.
#' @param kmax Largest order (default `min(n - 1, 80)`).
#' @param type `"presence"` (shared species), `"abundance"` (summed minimum relative
#'   abundance) or `"dominance"` (species dominant in all sites; uses `p`).
#' @param p Cumulative abundance share defining dominance when `type = "dominance"`.
#' @return A data frame with columns `order`, `zeta` and `retention`.
#' @noRd
#' @examples
#' set.seed(1)
#' x <- matrix(rpois(400, 1), 40, 10)
#' head(.zeta_curve(x, kmax = 10))
#'
#' @section Assumptions and limitations:
#'   Uniform distinct-site sets define the finite community target. Retention is undefined for the first order and when the previous order has zero sharing.
#' @references
#'   Hui, C. and McGeoch, M. A. (2014). Zeta diversity as a concept and metric that unifies incidence-based biodiversity patterns. *The American Naturalist* 184, 684–694. \doi{10.1086/678125}.
.zeta_curve <- function(x, kmax = NULL, type = c("presence", "abundance", "dominance"), p = 0.8) {
  type <- match.arg(type)
  x <- .as_abundance(x)
  n <- nrow(x)
  if (is.null(kmax)) kmax <- min(n - 1, 80)
  kmax <- min(kmax, n)
  if (type == "dominance") x <- zeta_dominance_matrix(x, p)
  ks <- seq_len(kmax)
  z <- vapply(ks, function(k) {
    if (type == "abundance") sum(.species_zeta_abundance(x, k)) else sum(.species_zeta_presence(x, k))
  }, numeric(1))
  data.frame(order = ks, zeta = z, retention = c(NA_real_, z[-1] / z[-length(z)]))
}

#' Breakpoint of the zeta retention rate
#'
#' The first order at which the retention rate reaches a given fraction (default 97%) of
#' its maximum. Beyond it the species still shared are, essentially, those that occupy
#' most sites.
#'
#' @param curve A result from [zeta_diversity()].
#' @param level Fraction of the maximum retention rate (default 0.97).
#' @return An integer order.
#' @export
#' @examples
#' set.seed(1)
#' x <- matrix(rbinom(2000, 1, runif(2000, 0.05, 0.9)), 100, 20)
#' zeta_break(zeta_diversity(x, max_order = 80))
#'
#' @section Assumptions and limitations:
#'   This breakpoint is a descriptive summary of the observed curve. A flat, short or sparsely supported retention profile can leave the breakpoint weakly determined.
#' @references
#'   Hui, C. and McGeoch, M. A. (2014). Zeta diversity as a concept and metric that unifies incidence-based biodiversity patterns. *The American Naturalist* 184, 684–694. \doi{10.1086/678125}.
zeta_break <- function(curve, level = 0.97) {
  r <- curve$retention
  ok <- is.finite(r) & curve$zeta > 1e-12
  if (!any(ok)) return(NA_integer_)
  ks <- curve$order[ok]
  rr <- r[ok]
  as.integer(ks[which(rr >= level * max(rr))[1]])
}

.as_abundance <- function(x) {
  x <- as.matrix(x)
  if (!is.numeric(x)) stop("`community` must be numeric.")
  x[is.na(x)] <- 0
  if (any(x < 0)) stop("`community` cannot contain negative values.")
  x
}


#' Decompose the abundance zeta of an order into occurrence and local abundance
#'
#' The zeta diversity of abundance (mean summed minimum relative abundance of `order` sites) is a sum over
#' species of the probability that the species is shared by a random set of `order` sites, `P_s(k) = C(o_s, k) / C(n, k)`,
#' times `m_s(k)`, the mean minimum relative abundance of the species over the sets of `order` of the sites it occupies.
#' The abundance weight of a species is therefore its occurrence weight multiplied by `m_s(k)` and renormalised, and
#' the ratio of the abundance to the occurrence zeta is the occurrence-weighted mean of `m_s(k)`.
#'
#' @param community Numeric sites x species matrix (abundance).
#' @param order Zeta order (integer >= 1).
#' @return A data frame with one row per species: occupancy `o`, `P` (probability shared by `order` sites), `m` (mean minimum
#'   relative abundance when shared, `NA` if the species is never shared), `term_abundance` (`P * m`), the
#'   occurrence weight `w_occ` and the abundance weight `w_abu`; the attribute `ratio` is the abundance to occurrence zeta.
#' @export
#' @examples
#' set.seed(1)
#' x <- matrix(rpois(200, 1), 20, 10)
#' zeta_decompose(x, 3)
#'
#' @section Assumptions and limitations:
#'   This function partitions shared abundance by species into sharing probability and conditional minimum. Use [msgdum_component_response()] to partition relative-abundance dissimilarity.
#' @references
#'   Hui, C. and McGeoch, M. A. (2014). Zeta diversity as a concept and metric that unifies incidence-based biodiversity patterns. *The American Naturalist* 184, 684–694. \doi{10.1086/678125}.
zeta_decompose <- function(community, order) {
  community <- .as_abundance(community)
  P <- .species_zeta_presence(community, order)
  term <- .species_zeta_abundance(community, order)
  m <- ifelse(P > 0, term / P, NA_real_)
  out <- data.frame(o = colSums(community > 0), P = P, m = m, term_abundance = term,
                    w_occ = if (sum(P) > 0) P / sum(P) else 0, w_abu = if (sum(term) > 0) term / sum(term) else 0)
  attr(out, "ratio") <- if (sum(P) > 0) sum(term) / sum(P) else NA_real_
  out
}
