st6_metrics <- c("incidence", "turnover", "nestedness", "abundance", "occupancy", "numerical", "dominance")

# Dissimilarity of arbitrary combinations of observed communities. Undefined denominators give NA.
st6_dissimilarity <- function(p, idx, dominance = FALSE) {
  storage.mode(idx) <- "integer"
  m <- if (is.null(p$a)) p$x + 0 else p$a + 0
  d <- matrix(0L, 0L, 0L)
  if (dominance) {
    if (is.null(p$a)) stop("Dominance needs abundance.")
    d <- zetaGDUM::dominance_matrix(p$a, .8) > 0
    storage.mode(d) <- "integer"
  }
  out <- st6_diversity_cpp(m, idx, !is.null(p$a), d)
  for (j in intersect(st6_metrics, colnames(out))) {
    v <- out[, j]
    if (any(v < -1e-10 | v > 1 + 1e-10, na.rm = TRUE)) stop("Invalid normalized dissimilarity.")
    out[, j] <- pmin(pmax(v, 0), 1)
  }
  out
}
