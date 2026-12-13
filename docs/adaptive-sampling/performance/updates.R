# One process per benchmark cell. Run all cells with run.py.
library(multisite)
args <- commandArgs(TRUE)
method <- args[1]
dimension <- as.integer(args[2])
budget <- as.integer(args[3])
ns <- asNamespace("multisite")
set.seed(123)
loadings <- matrix(rnorm(3L * dimension), 3L)
draw <- function(n) {
  matrix(rnorm(n * 3L), n) %*% loadings +
    matrix(rnorm(n * dimension, sd = .28), n)
}
reference <- draw(300L)
reference[seq_len(30L), ] <- reference[seq_len(30L), ] + 2.5
tolerance <- .25
batch_size <- 10000L
project <- function(x) ns$.coverage_project(x, projection)
elapsed <- system.time({
  best <- rep(Inf, nrow(reference))
  covered <- rep(FALSE, nrow(reference))
  state <- NULL
  if (startsWith(method, "PCA")) {
    q <- as.integer(sub("PCA ", "", method))
    projection <- ns$.coverage_projection(reference, q)
    index <- ns$coverage_reference_index_cpp(reference, project(reference))
  }
  if (method == "Whole-sample exact") sampled <- matrix(0, budget, dimension)
  for (start in seq.int(1L, budget, by = batch_size)) {
    rows <- seq.int(start, min(start + batch_size - 1L, budget))
    batch <- draw(length(rows))
    if (method == "Whole-sample exact") {
      sampled[rows, ] <- batch
    } else if (method == "Streaming exact") {
      best <- pmin(best, ns$.coverage_nearest(batch, reference))
    } else if (method == "Streaming exact with incumbents") {
      state <- ns$.coverage_nearest_update(reference, batch, state)
      best <- state$best
    } else if (method == "Streaming radius") {
      covered <- ns$.coverage_binary_update(reference, batch, covered, tolerance)
    } else if (!all(covered)) {
      covered <- ns$coverage_projected_update_cpp(index, batch, project(batch), tolerance)
    }
  }
  if (method == "Whole-sample exact") best <- ns$.coverage_nearest(sampled, reference)
  if (grepl("exact", method, fixed = TRUE)) covered <- best <= tolerance
})[["elapsed"]]
cat(sprintf("%.6f\t%s\t%s\n", elapsed, paste(as.integer(covered), collapse = ""),
            if (grepl("exact", method, fixed = TRUE))
              paste(format(best, digits = 14, scientific = TRUE), collapse = ",") else ""))
