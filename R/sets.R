#' Sample sets of sites
#'
#' All pairs when `k = 2` and the number of pairs does not exceed `n_sets`; otherwise `n_sets`
#' random sets of `order` distinct sites.
#'
#' @param n_sites Number of sites.
#' @param order Set size (zeta order).
#' @param n_sets Maximum number of sets.
#' @param seed Optional random seed.
#' @return Integer matrix with one set per row (1-based site indices).
#' @export
#' @examples
#' dim(sample_sets(20, 2))
#' dim(sample_sets(100, 5, n_sets = 1000, seed = 1))
#'
#' @section Assumptions and limitations:
#'   Each set contains distinct sites. Increasing the number of combinations improves numerical integration over the sampled sites and cannot increase the number of observed sites.
#' @references
#'   McGeoch, M. A. et al. (2019). Measuring continuous compositional change using decline and decay in zeta diversity. *Ecology* 100, e02832. \doi{10.1002/ecy.2832}.
sample_sets <- function(n_sites, order, n_sets = 2e4, seed = NULL) {
  if (order < 2 || order > n_sites) stop("`order` must be between 2 and `n_sites`.")
  if (!is.null(seed)) set.seed(seed)
  if (order == 2 && choose(n_sites, 2) <= n_sets) {
    idx <- t(utils::combn(n_sites, 2))
  } else if (length(n_sets) == 1L && is.finite(n_sets) && n_sets >= 100000L &&
      n_sets == floor(n_sets) && n_sets <= .Machine$integer.max && order <= 32L && n_sites <= 1e7) {
    idx <- uniform_model_sets_cpp(n_sites, order, n_sets)
  } else {
    idx <- t(vapply(seq_len(n_sets), function(j) sample.int(n_sites, order), integer(order)))
  }
  storage.mode(idx) <- "integer"
  idx
}

#' Set-wise similarity components
#'
#' For each set of sites, computes shared species, minimum and mean richness, the
#' Simpson-type similarity (`shared / min richness`; replacement, or turnover), the
#' Sorensen-type similarity (`shared / mean richness`; total) and the nestedness-resultant
#' component (their difference), so that `1 - total = (1 - turnover) + nestedness`. With
#' abundance data it returns the abundance-based counterparts: the summed minimum abundance
#' `a`, balanced variation (`a / min total abundance`), the Bray-Curtis-type similarity
#' (`a / mean total abundance`) and the abundance-gradient component (their difference).
#' For pairs these are the Baselga (2010, 2013) components.
#'
#' @param community Numeric sites x species matrix. If it contains values other than 0/1 the
#'   abundance components are returned as well.
#' @param idx Integer matrix of sets (rows) from [sample_sets()].
#' @param abundance Logical; compute abundance components (default: if `community` is not binary).
#' @return A data frame with one row per set.
#' @export
#' @examples
#' set.seed(1)
#' x <- matrix(rpois(300, 1), 30, 10)
#' idx <- sample_sets(30, 3, n_sets = 500, seed = 2)
#' head(zeta_sets(x, idx))
#'
#' @section Assumptions and limitations:
#'   Each index row represents a set of distinct sites. Denominators of zero give missing similarities. The raw-count results are sensitive to sampling effort and site totals.
#' @references
#'   Baselga, A. (2013). Separating the two components of abundance-based dissimilarity. *Methods in Ecology and Evolution* 4, 552–557. \doi{10.1111/2041-210X.12029}. This is background for the pairwise raw-abundance partition.
zeta_sets <- function(community, idx, abundance = NULL) {
  community <- .as_abundance(community)
  if (is.null(abundance)) abundance <- any(community > 1 | (community > 0 & community < 1))
  P <- (community > 0) * 1L
  storage.mode(P) <- "integer"
  idx <- as.matrix(idx)
  if (!is.numeric(idx) || !nrow(idx) || !ncol(idx) || any(!is.finite(idx)) ||
      any(idx != floor(idx) | idx < 1L | idx > nrow(community))) {
    stop("`idx` must contain valid integer site indices.")
  }
  storage.mode(idx) <- "integer"
  rich <- rowSums(P)
  rs <- matrix(rich[idx], nrow(idx))
  m <- apply(rs, 1, min)
  rb <- rowMeans(rs)
  sh <- shared_species_cpp(P, idx)
  out <- data.frame(shared = sh, richness_min = m, richness_mean = rb,
                    turnover = ifelse(m > 0, sh / m, NA_real_), total = ifelse(rb > 0, sh / rb, NA_real_))
  out$nestedness <- out$turnover - out$total
  out$richness_heterogeneity <- ifelse(rb > 0, 1 - m / rb, NA_real_)
  if (abundance) {
    a <- min_abundance_cpp(community, idx)
    tot <- rowSums(community)
    ns <- matrix(tot[idx], nrow(idx))
    nmin <- apply(ns, 1, min)
    nbar <- rowMeans(ns)
    out$abundance_shared <- a
    out$abundance_min_total <- nmin
    out$abundance_mean_total <- nbar
    out$balanced <- ifelse(nmin > 0, a / nmin, NA_real_)
    out$bray_curtis <- ifelse(nbar > 0, a / nbar, NA_real_)
    out$gradient <- out$balanced - out$bray_curtis
    out$abundance_heterogeneity <- ifelse(nbar > 0, 1 - nmin / nbar, NA_real_)
  }
  out
}

#' Pairwise partitions of dissimilarity
#'
#' For every pair of sites returns (a) the Baselga (2010) partition of Sorensen dissimilarity
#' into turnover (Simpson, `min(b, c) / (a + min(b, c))`) and nestedness-resultant, and (b) the
#' Podani-Schmera / Legendre (2014) Jaccard-based partition into replacement
#' (`2 min(b, c) / (a + b + c)`) and richness difference (`|b - c| / (a + b + c)`), where
#' `a` is the number of shared species and `b`, `c` the species unique to each site.
#' These are defined for pairs only; for sets use [zeta_sets()].
#'
#' @param community Numeric sites x species matrix (only presence is used).
#' @return A data frame with one row per pair and columns `i`, `j`, `a`, `b`, `c`,
#'   `sorensen`, `simpson`, `nestedness`, `jaccard`, `replacement`, `richness_difference`.
#' @export
#' @examples
#' set.seed(1)
#' x <- matrix(rbinom(300, 1, 0.3), 30, 10)
#' head(zeta_pair_partition(x))
#'
#' @section Assumptions and limitations:
#'   Both sites must be comparable in sampling and taxonomy. Undefined terms arise when their richness denominator is zero. Enumerating all pairs requires quadratic storage.
#' @references
#'   Baselga, A. (2010). Partitioning the turnover and nestedness components of beta diversity. *Global Ecology and Biogeography* 19, 134–143. \doi{10.1111/j.1466-8238.2009.00490.x}.
zeta_pair_partition <- function(community) {
  community <- .as_abundance(community)
  P <- (community > 0) * 1
  idx <- t(utils::combn(nrow(P), 2))
  a <- rowSums(P[idx[, 1], , drop = FALSE] * P[idx[, 2], , drop = FALSE])
  r <- rowSums(P)
  b <- r[idx[, 1]] - a
  cc <- r[idx[, 2]] - a
  sor <- (b + cc) / (2 * a + b + cc)
  sim <- ifelse(a + pmin(b, cc) > 0, pmin(b, cc) / (a + pmin(b, cc)), NA_real_)
  jac <- (b + cc) / (a + b + cc)
  data.frame(i = idx[, 1], j = idx[, 2], a = a, b = b, c = cc, sorensen = sor, simpson = sim, nestedness = sor - sim,
             jaccard = jac, replacement = 2 * pmin(b, cc) / (a + b + cc), richness_difference = abs(b - cc) / (a + b + cc))
}

#' Sample sets of sites from a weighted distribution
#'
#' Draws `n_sets` sets of `order` distinct sites with probability proportional to the product of the site weights
#' (conditional Poisson sampling). This is the distribution that the set weights of [sample_set_weights()] define over
#' all sets, so every sampled set has the same weight and the effective number of sets equals `n_sets`; weighting uniformly
#' sampled sets instead concentrates the weight on a few sets at high orders.
#'
#' @param site_weights Positive site weights, for example one column of [sample_site_weights()].
#' @param order Number of sites per set.
#' @param n_sets Number of sets.
#' @param seed Optional random seed.
#' @return An integer matrix with `n_sets` rows and `order` columns of site indices.
#' @export
#' @examples
#' w <- sample_site_weights(50, 1, seed = 1)[, 1]
#' idx <- sample_sets_weighted(w, order = 5, n_sets = 100, seed = 1)
#' dim(idx)
#'
#' @section Assumptions and limitations:
#'   With unequal weights, the estimand is the product-weighted distribution of sets. Repeated sets can occur.
#' @references
#'   McGeoch, M. A. et al. (2019). Measuring continuous compositional change using decline and decay in zeta diversity. *Ecology* 100, e02832. \doi{10.1002/ecy.2832}.
sample_sets_weighted <- function(site_weights, order, n_sets = 1e4, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  if (order < 2) stop("`order` must be at least 2.")
  cps_sets_cpp(as.numeric(site_weights), as.integer(order), as.integer(n_sets))
}
