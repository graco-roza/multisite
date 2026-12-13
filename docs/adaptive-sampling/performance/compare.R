# Compare objects saved by profile.R against different installed versions.
args <- commandArgs(TRUE)
before <- readRDS(args[1L])
after <- readRDS(args[2L])
same <- function(x, y) stopifnot(isTRUE(all.equal(x, y, tolerance = 1e-10)))
same(before$uncertainty, after$uncertainty)
for (k in names(before$results)) {
  a <- before$results[[k]]
  b <- after$results[[k]]
  same(a, b)
}
cat("Identical seeded combinations and equivalent histories, audits and design diagnostics.\n")
