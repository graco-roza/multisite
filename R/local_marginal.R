#' Calculate local marginal loss of shared composition
#'
#' At order `k`, a reference group `K` contains `k - 1` distinct sites
#' drawn uniformly from the sites other than the focal site `i`. The
#' marginal loss is the expectation of the shared composition of `K`
#' minus that of `K` after adding `i`. Shared composition is the sum of
#' taxon-wise minima of binary occurrences or within-site proportions.
#'
#' @inheritParams msgdum
#' @param order One or more distinct group sizes from two through the
#'   number of sites. Defaults to two. The order includes the focal site.
#' @param type Use relative abundance (`"abundance"`, default) or incidence
#'   (`"incidence"`). Incidence loss is in richness units. It is not divided
#'   by focal-site richness.
#' @details The exact calculation sums each taxon's positive abundance
#'   increments above the focal abundance, weighted by the probability
#'   that all reference sites reach the corresponding threshold. With
#'   incidence, a taxon contributes only when absent at the focal site.
#'   Neither calculation enumerates groups.
#'
#'   The mean raw marginal loss at order `k` equals regional zeta at `k - 1`
#'   minus regional zeta at `k`. For relative abundance at order two, the
#'   normalised marginal contributions equal abundance-based LCZD when
#'   total loss is positive. At the maximum order, raw marginal loss is the
#'   shared composition restored by excluding the focal site.
#'
#' @returns A `local_marginal` data frame with `site`, `order`, raw `marginal`
#'   loss, and two additive components. `occupancy` is the loss associated
#'   with taxa absent from the focal site. `heterogeneity` is the loss
#'   associated with lower positive relative abundance and is zero for
#'   incidence. These directional components differ from the symmetric
#'   components of [zeta_partition()]. `contribution` is the site's share
#'   of total marginal loss at its order. `rank` is the descending rank of
#'   that loss, averaging ties. Both are `NA` if total loss is zero. When
#'   coordinates are supplied, `x` and `y` contain those coordinates.
#' @section Assumptions and limitations:
#'   Supply complete observations. Abundance requires positive site totals.
#'   The expectation refers to the observed site pool, giving each reference
#'   group equal weight. Coordinates support mapping. Raw marginal loss
#'   describes absolute change across orders, while relative contributions
#'   describe allocation among sites within each order.
#' @references
#'   Hui, C. and McGeoch, M. A. (2014). Zeta diversity as a concept and metric
#'   that unifies incidence-based biodiversity patterns. *The American
#'   Naturalist* 184, 684–694. \doi{10.1086/678125}.
#' @seealso [lczd()], [local_retention()], [zeta_conditional()], [zeta_diversity()]
#' @examples
#' data(bci_1985)
#' result <- local_marginal(bci_1985$community, order = c(2, 10, 20))
#' plot(result, sites = bci_1985$focal_sites)
#' @export
local_marginal <- function(community, order = 2L, type = c("abundance", "incidence"),
                           coordinates = NULL, lonlat = FALSE) {
  type <- match.arg(type)
  if (anyNA(community)) stop("Supply complete community observations.", call. = FALSE)
  q <- .conditional_community(community, relative = type == "abundance")
  n <- nrow(q)
  if (!length(order) || anyDuplicated(order)) stop("Provide distinct orders.", call. = FALSE)
  order <- vapply(order, .zeta_order_integer, integer(1L), n = n, minimum = 2L)
  site <- if (is.null(rownames(q))) seq_len(n) else rownames(q)
  if (anyNA(site) || anyDuplicated(site) || any(!nzchar(site))) {
    stop("Site names must be unique and nonempty.", call. = FALSE)
  }
  xy <- .msgdum_coordinates(coordinates, n, lonlat)
  parts <- local_marginal_cpp(q, order, type == "abundance")
  tolerance <- 1e-10
  if (any(!is.finite(parts$occupancy) | parts$occupancy < -tolerance) ||
      any(!is.finite(parts$heterogeneity) | parts$heterogeneity < -tolerance)) {
    stop("Marginal loss contains invalid components (tolerance 1e-10).", call. = FALSE)
  }
  result <- lapply(seq_along(order), function(j) {
    occupancy <- pmax(0, parts$occupancy[, j])
    heterogeneity <- pmax(0, parts$heterogeneity[, j])
    marginal <- occupancy + heterogeneity
    total <- sum(marginal)
    if (!is.finite(total)) stop("Marginal loss is not finite.", call. = FALSE)
    out <- data.frame(site, order = order[j], marginal, occupancy, heterogeneity,
                      contribution = if (total > 0) marginal / total else NA_real_,
                      rank = if (total > 0) rank(-marginal) else NA_real_)
    if (!is.null(xy)) {
      out$x <- xy[, 1L]
      out$y <- xy[, 2L]
    }
    out
  })
  structure(do.call(rbind, result), class = c("local_marginal", "data.frame"),
            representation = type, lonlat = lonlat)
}
