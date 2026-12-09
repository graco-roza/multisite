#' Describe how much composition sites share
#'
#' Calculate exact zeta decline and retention across orders. Order `k` is
#' the number of sites in a group. Incidence zeta is mean shared richness.
#' Abundance zeta sums shared within-site proportions across taxa.
#' @inheritParams msgdum
#' @param type Use site incidence (default), relative abundance, or shared
#'   incidence of locally dominant taxa (`"dominance"`).
#' @param p Cumulative relative-abundance threshold for local dominance.
#'   Defaults to 0.8 and applies only to `type = "dominance"`.
#' @param max_order Largest order to calculate. Defaults to the smaller of
#'   10 and the number of sites.
#' @returns A table with order (`k`), shared composition (`zeta`) and the
#'   proportion retained from the previous order (`retention`). Use [plot()]
#'   with `type = "decline"` or `type = "retention"`.
#' @seealso [zeta_species()], [zeta_dominance_matrix()]
#' @examples
#' data(epa_lakes)
#' plot(zeta_diversity(epa_lakes$community, max_order = 6))
#' @export
zeta_diversity <- function(community, max_order = min(10L, nrow(community)),
                           type = c("incidence", "abundance", "dominance"), p = 0.8) {
  type <- match.arg(type)
  k <- .zeta_order_integer(max_order, nrow(community))
  z <- .zeta_curve(community, kmax = k, type = if (type == "incidence") "presence" else type, p = p)
  structure(z, class = c("zeta_diversity", class(z)), representation = type)
}

#' Find the taxa contributing to shared composition
#'
#' Calculate each taxon's exact expected contribution at a selected order.
#' A taxon must occur in at least `order` sites to contribute to shared
#' composition. In abundance analyses its contribution also depends on how
#' much of its relative abundance is shared.
#' @inheritParams msgdum
#' @returns One row per taxon. `expected_minimum` is its contribution to
#'   zeta. `dissimilarity` is the difference between the marginal mean
#'   and expected minimum. For incidence, these quantities are in richness
#'   units. Use [plot()] to display the largest contributions.
#' @seealso [zeta_diversity()], [zeta_species_sets()]
#' @examples
#' data(epa_lakes)
#' plot(zeta_species(epa_lakes$community, order = 3))
#' @export
zeta_species <- function(community, order = 2L, type = c("abundance", "incidence")) {
  type <- match.arg(type)
  out <- .zeta_species_expected(community, order,
                                         type = if (type == "incidence") "presence" else "relative")
  structure(out, class = c("zeta_species", class(out)), representation = type, order = order)
}

#' Partition relative-abundance composition across sites
#'
#' Summarise shared composition, occupancy-associated dissimilarity and
#' abundance heterogeneity. The three components sum to one. The default
#' evaluates every group of sites using the validated set-level partition.
#'
#' @inheritParams msgdum
#' @param order One or more group sizes. Defaults to two.
#' @param strata Optional stratum labels for environmental sampling. Required
#'   when `sampling = "environmental"` because this function takes no
#'   environmental predictors.
#' @returns A table of mean shared composition (`C`), occupancy-associated
#'   dissimilarity (`O`) and abundance heterogeneity (`H`) by order.
#'   Use [plot()] for stacked bars.
#' @seealso [msgdum_component_response()], [msgdum_components()]
#' @examples
#' data(epa_lakes)
#' plot(zeta_partition(epa_lakes$community, order = 2:3, sampling = "random", seed = 13))
#' @export
zeta_partition <- function(community, order = 2L, sampling = "exact",
                           n_sets = 3000L, seed = NULL, strata = NULL) {
  community <- .conditional_community(community)
  sampling <- .msgdum_sampling(sampling)
  n_sets <- .set_design_integer(n_sets, "n_sets")
  order <- vapply(order, .zeta_order_integer, integer(1L), n = nrow(community), minimum = 2L)
  if (!length(order) || anyDuplicated(order)) stop("Supply distinct orders.", call. = FALSE)
  partition <- function() do.call(rbind, lapply(order, function(k) {
    sets <- .msgdum_sets(community, k, sampling, n_sets, strata)
    d <- msgdum_component_response(community, sets$idx)
    means <- colSums(d * (sets$weights / sum(sets$weights)))
    data.frame(order = k, C = 1 - means[["total"]], O = means[["occupancy"]],
               H = means[["heterogeneity"]], n_sets = nrow(sets$idx))
  }))
  out <- if (is.null(seed)) partition() else withr::with_seed(seed, partition())
  structure(out, class = c("zeta_partition", class(out)))
}

#' Calculate each site's contribution to zeta dissimilarity
#'
#' A site's LCZD is its share of total conditional dissimilarity at the
#' chosen order. Supply coordinates to map how distinctiveness varies
#' across the study area.
#' @inheritParams msgdum
#' @param order One or more group sizes.
#' @param type Use exact relative-abundance (`"abundance"`, default) or
#'   unnormalised incidence dissimilarity (`"incidence"`). Use
#'   `"normalised"` for richness-normalised incidence with supplied groups.
#' @param idx A matrix with one group of distinct site indices per row.
#'   Required only for richness-normalised incidence, which uses a single
#'   order. Use [sample_sets()] to construct the groups.
#' @param sampling_weights Optional target-to-proposal weights for the
#'   supplied groups. By default all supplied groups receive equal weight.
#' @returns A table of expected shared composition, dissimilarity, LCZD and
#'   rank by site and order. The LCZD shares sum to one within an order with
#'   nonzero dissimilarity. Use [plot()] to map or rank sites.
#' @seealso [local_retention()], [zeta_conditional_dissimilarity()]
#' @examples
#' data(epa_lakes)
#' distinctiveness <- lczd(epa_lakes$community, coordinates = epa_lakes$coordinates,
#'                         lonlat = TRUE)
#' plot(distinctiveness)
#' @export
lczd <- function(community, order = 2L, type = c("abundance", "incidence", "normalised"),
                 coordinates = NULL, lonlat = FALSE, idx = NULL, sampling_weights = NULL) {
  type <- match.arg(type)
  out <- .lczd(community, k = order, type = if (type == "abundance") "relative" else type,
               idx = idx, sampling_weights = sampling_weights)
  xy <- .msgdum_coordinates(coordinates, nrow(community), lonlat)
  if (!is.null(xy)) {
    ids <- if (is.null(rownames(community))) seq_len(nrow(community)) else rownames(community)
    at <- match(out$site, ids)
    out$x <- xy[at, 1L]
    out$y <- xy[at, 2L]
  }
  structure(out, class = c("lczd", class(out)), lonlat = lonlat)
}

#' Calculate local retention profiles
#'
#' Follow how much of a focal site's composition is shared as more sites
#' are added to the group. Calculations are exact for both incidence and
#' relative abundance.
#' @inheritParams msgdum
#' @param type Use relative abundance (default) or incidence normalised by
#'   each focal site's richness.
#' @param max_order Largest group size. The default uses all possible orders.
#' @returns A `local_retention` object containing a site summary, retention
#'   profile and retention loss. `T` sums retention across the orders used
#'   and `T_full` gives the sum across all orders. Use [plot()] to display
#'   selected sites or all profiles.
#' @seealso [lczd()], [zeta_conditional()]
#' @examples
#' data(epa_lakes)
#' retention <- local_retention(epa_lakes$community, max_order = 6)
#' plot(retention, sites = c("NLA17_NV-10018", "NLA17_GA-10001"))
#' @export
local_retention <- function(community, max_order = NULL, type = c("abundance", "incidence")) {
  type <- match.arg(type)
  out <- .local_retention(community, type = if (type == "abundance") "relative" else "occurrence",
                              max_order = max_order)
  structure(out, class = "local_retention", representation = type)
}
