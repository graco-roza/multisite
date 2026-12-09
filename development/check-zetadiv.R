# Run with multisite and zetadiv installed in the active R library.
library(multisite)
data(epa_lakes)
community <- epa_lakes$community[seq_len(8), , drop = FALSE]
incidence <- as.data.frame(1L * (community > 0))
orders <- seq_len(5)
normalizations <- c(sorensen = "Sorensen", simpson = "Simpson", jaccard = "Jaccard")

# Both functions enumerate every combination for the exact comparison.
for (rescale in c(FALSE, TRUE)) {
  actual <- zeta_diversity(community, max_order = max(orders), rescale = rescale)
  expected <- zetadiv::Zeta.decline.ex(incidence, orders = orders, rescale = rescale, plot = FALSE)
  stopifnot(isTRUE(all.equal(actual$zeta, expected$zeta.val, tolerance = 1e-12)))
}

# With the same seed, both functions use the same sample.int draws in
# order, switching to enumeration whenever the group count fits the budget.
for (budget in c(100L, 12L)) {
  for (normalization in names(normalizations)) {
    actual <- zeta_diversity(community, max_order = max(orders), normalize = normalization,
                             n_sets = budget, seed = 41)
    set.seed(41)
    expected <- vapply(orders, function(k) {
      zetadiv::Zeta.order.mc(incidence, order = k, sam = budget,
                            normalize = normalizations[[normalization]])$zeta.val
    }, numeric(1L))
    stopifnot(isTRUE(all.equal(actual$zeta, expected, tolerance = 1e-12)))
    cat(normalization, "budget", budget, "maximum absolute difference:",
        max(abs(actual$zeta - expected)), "\n")
  }
}
