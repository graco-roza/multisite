#' Describe how much composition sites share
#'
#' Calculate zeta decline and retention across orders. Order `k` is
#' the number of sites in a group. Incidence zeta is mean shared richness.
#' Abundance zeta sums shared within-site proportions across taxa.
#' @inheritParams msgdum
#' @param type Use site incidence (default), relative abundance, or shared
#'   incidence of locally dominant taxa (`"dominance"`).
#' @param p Cumulative relative-abundance threshold for local dominance.
#'   Defaults to 0.8 and applies only to `type = "dominance"`.
#' @param max_order Largest order to calculate. Defaults to the smaller of
#'   10 and the number of sites.
#' @param rescale Divide the curve by its first-order value. Defaults to
#'   `FALSE`. Rescaling requires a positive first-order value and leaves
#'   retention unchanged. A richness-normalised curve already starts at one
#'   when at least one site contains taxa.
#' @param normalize Richness normalisation for `type = "incidence"`. Defaults
#'   to `"none"`. For each group, divide its shared richness by the mean
#'   site richness (`"sorensen"`), minimum site richness (`"simpson"`), or
#'   richness of the union (`"jaccard"`), then average the resulting ratios.
#' @param n_sets For richness normalisation, maximum number of groups to
#'   evaluate per order. The default (`NULL`) enumerates all groups. If the
#'   number exceeds `n_sets`, draw that many uniform groups independently,
#'   with distinct sites within each group. Orders within the budget are exact.
#' @param seed Optional random seed for group sampling.
#' @details Raw zeta uses exact analytical expectations, including when
#'   `rescale = TRUE`. Richness-normalised incidence zeta requires evaluating
#'   site groups. Enumeration is exact and can be costly at high orders.
#'   Groups with zero denominators are omitted. An order with no defined
#'   group similarities is `NA`.
#' @returns A table with `order`, shared composition (`zeta`) and the
#'   ratio to the preceding order (`retention`). Use [plot()] with
#'   `type = "decline"` or `type = "retention"`. For richness normalisation,
#'   the `calculation` attribute gives the method per order (`"exact"` or
#'   `"sampled"`).
#' @seealso [zeta_species()], [zeta_sets()], [zeta_dominance_matrix()]
#' @references
#' Hui, C. and McGeoch, M. A. (2014). Zeta diversity as a concept and metric
#' that unifies incidence-based biodiversity patterns. *The American
#' Naturalist* 184, 684–694. \doi{10.1086/678125}.
#'
#' Latombe, G., Hui, C. and McGeoch, M. A. (2017). Multi-site generalised
#' dissimilarity modelling: using zeta diversity to differentiate drivers of
#' turnover in rare and widespread species. *Methods in Ecology and Evolution*
#' 8, 431–442. \doi{10.1111/2041-210X.12756}.
#'
#' Latombe, G., McGeoch, M., Nipperess, D. and Hui, C. (2025). *zetadiv:
#' Functions to Compute Compositional Turnover Using Zeta Diversity*.
#' R package. \url{https://CRAN.R-project.org/package=zetadiv}
#' @examples
#' data(epa_lakes)
#' plot(zeta_diversity(epa_lakes$community, max_order = 6, rescale = TRUE))
#' zeta_diversity(epa_lakes$community, max_order = 3, normalize = "jaccard",
#'                n_sets = 1000, seed = 12)
#' @export
zeta_diversity <- function(community, max_order = min(10L, nrow(community)),
                           type = c("incidence", "abundance", "dominance"), p = 0.8,
                           rescale = FALSE,
                           normalize = c("none", "sorensen", "simpson", "jaccard"),
                           n_sets = NULL, seed = NULL) {
  type <- match.arg(type)
  normalize <- match.arg(normalize)
  if (!is.logical(rescale) || length(rescale) != 1L || is.na(rescale)) {
    stop("`rescale` must be TRUE or FALSE.", call. = FALSE)
  }
  k <- .zeta_order_integer(max_order, nrow(community))
  if (normalize == "none") {
    if (!is.null(n_sets)) stop("`n_sets` is only used for richness normalisation.", call. = FALSE)
    z <- .zeta_curve(community, kmax = k, type = if (type == "incidence") "presence" else type, p = p)
  } else {
    if (type != "incidence") stop("Richness normalisation requires `type = \"incidence\"`.", call. = FALSE)
    budget <- if (is.null(n_sets)) Inf else .set_design_integer(n_sets, "n_sets")
    z <- .zeta_normalised_curve(community, k, normalize, budget, seed)
    attr(z, "normalization") <- normalize
  }
  if (rescale) {
    first <- z$zeta[1L]
    if (!is.finite(first) || first <= 0) {
      stop("Rescaling requires a positive first-order value.", call. = FALSE)
    }
    z$zeta <- z$zeta / first
    attr(z, "rescaled") <- TRUE
  }
  structure(z, class = c("zeta_diversity", class(z)), representation = type)
}

.zeta_normalised_curve <- function(community, k, normalize, budget, seed) {
  presence <- (.conditional_community(community) > 0) * 1L
  n <- nrow(presence)
  orders <- seq_len(k)
  sampled <- choose(n, orders) > budget & orders > 1L
  if (any(!sampled & lchoose(n, orders) + log(orders) > log(.Machine$integer.max))) {
    stop("Too many groups to enumerate. Supply an `n_sets` budget.", call. = FALSE)
  }
  absence <- if (normalize == "jaccard") 1L - presence
  evaluate <- function(order) {
    idx <- if (sampled[order]) sample_sets(n, order, n_sets = budget) else t(utils::combn(n, order))
    groups <- zeta_sets(presence, idx, abundance = FALSE)
    similarity <- switch(normalize,
      sorensen = groups$total,
      simpson = groups$turnover,
      jaccard = {
        union <- ncol(presence) - shared_species_cpp(absence, idx)
        ifelse(union > 0, groups$shared / union, NA_real_)
      }
    )
    if (all(is.na(similarity))) NA_real_ else mean(similarity, na.rm = TRUE)
  }
  calculate <- function() vapply(orders, evaluate, numeric(1L))
  z <- if (is.null(seed) || !any(sampled)) calculate() else withr::with_seed(seed, calculate())
  structure(data.frame(order = orders, zeta = z, retention = c(NA_real_, z[-1L] / z[-k])),
            calculation = ifelse(sampled, "sampled", "exact"))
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
#'   units. `occupancy` is the proportion of sites with the taxon and
#'   `local_abundance` its mean relative abundance where it is present.
#'   Use [plot()] to display the largest contributions, or
#'   `plot(x, type = "occupancy")` to see how the relationship between abundance
#'   and occupancy shapes shared composition.
#' @seealso [zeta_diversity()], [zeta_species_sets()]
#' @examples
#' data(epa_lakes)
#' species <- zeta_species(epa_lakes$community, order = 3)
#' plot(species)
#' plot(species, type = "occupancy", top = 6)
#' @export
zeta_species <- function(community, order = 2L, type = c("abundance", "incidence")) {
  type <- match.arg(type)
  out <- .zeta_species_expected(community, order,
                                         type = if (type == "incidence") "presence" else "relative")
  x <- .as_abundance(community)
  sites <- colSums(x > 0)
  out$occupancy <- sites / nrow(x)
  out$local_abundance <- if (type == "incidence") NA_real_ else ifelse(sites > 0, out$marginal_mean / out$occupancy, NA_real_)
  rownames(out) <- NULL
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
#' @param sampling Combination sampler. Defaults to `"exact"` for complete
#'   enumeration. For sampled calculations, choose `"random"`, `"balanced"`,
#'   `"species"` or `"environmental"` as in [msgdum()], or supply a result of
#'   [zeta_order_information()] to use its sampling plan.
#' @param n_sets Number of sampled groups (default 3000). Ignored under
#'   complete enumeration.
#' @param strata Optional stratum labels for environmental sampling. Required
#'   when `sampling = "environmental"` because this function takes no
#'   environmental predictors.
#' @returns A table of mean shared composition (`C`), occupancy-associated
#'   dissimilarity (`O`) and abundance heterogeneity (`H`) by order.
#'   Use [plot()] for stacked bars or `plot(x, type = "dissimilarity")` for
#'   the trajectories of occupancy-associated, abundance-heterogeneity and
#'   total dissimilarity. The three independently calculated means are checked
#'   against a closure tolerance of `1e-10` before closing the partition.
#' @seealso [msgdum_component_response()], [msgdum_components()]
#' @examples
#' data(epa_lakes)
#' plot(zeta_partition(epa_lakes$community, order = 2:3, sampling = "random", seed = 13))
#' @export
zeta_partition <- function(community, order = 2L, sampling = "exact",
                           n_sets = 3000L, seed = NULL, strata = NULL) {
  community <- .conditional_community(community)
  q <- .conditional_community(community, relative = TRUE)
  plan <- if (!is.character(sampling)) .zeta_plan(sampling)
  if (is.null(plan)) sampling <- match.arg(sampling, c("exact", "random", "balanced", "species", "environmental")) else
    for (k in order) .msgdum_plan(plan, community, k)
  n_sets <- .set_design_integer(n_sets, "n_sets")
  order <- vapply(order, .zeta_order_integer, integer(1L), n = nrow(community), minimum = 2L)
  if (!length(order) || anyDuplicated(order)) stop("Supply distinct orders.", call. = FALSE)
  partition <- function() do.call(rbind, lapply(order, function(k) {
    sets <- if (is.null(plan)) .msgdum_sets(community, k, sampling, n_sets, strata) else
      zeta_sampling_sets(plan, k)
    parts <- .relative_partition(q, sets$idx, weights = sets$weights)
    data.frame(order = k, C = parts[, "C"], O = parts[, "O"],
               H = parts[, "H"], n_sets = nrow(sets$idx), row.names = NULL)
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
#' @seealso [local_retention()], [local_marginal()], [zeta_conditional_dissimilarity()]
#' @examples
#' data(bci_1985)
#' distinctiveness <- lczd(bci_1985$community, coordinates = bci_1985$coordinates)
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
#'   selected sites or all profiles. Set `conditional = TRUE` in [plot()] to
#'   show retention relative to order two where pairwise retention is positive.
#' @seealso [lczd()], [local_marginal()], [zeta_conditional()]
#' @examples
#' data(bci_1985)
#' retention <- local_retention(bci_1985$community, max_order = 100)
#' plot(retention, sites = bci_1985$focal_sites)
#' @export
local_retention <- function(community, max_order = NULL, type = c("abundance", "incidence")) {
  type <- match.arg(type)
  out <- .local_retention(community, type = if (type == "abundance") "relative" else "occurrence",
                              max_order = max_order)
  structure(out, class = "local_retention", representation = type)
}
