# Small integrity checks for the benchmark protocol.
library(multisite)
root <- "docs/adaptive-sampling/information-budget/independent-validation"
source(file.path(root, "design.R"))
source(file.path(root, "common.R"))
source(file.path(root, "summary.R"))
source(file.path(root, "evaluate.R"))
a <- validation_communities("calibration")
b <- validation_communities("validation")
stopifnot(nrow(a) == 240L, nrow(b) == 240L, !length(intersect(a$seed, b$seed)),
          all(table(a$scenario) == 20L), all(table(b$scenario) == 20L))
columns <- c("richness", "occupancy", "filtering", "heterogeneity", "rarity", "correlation")
for (i in seq_along(columns)) {
  stopifnot(all(table(a[[columns[i]]]) == 120L),
            all(table(a$sites, a[[columns[i]]]) > 0),
            all(table(a$predictors, a[[columns[i]]]) > 0))
  for (j in seq_len(i - 1L)) stopifnot(all(table(a[[columns[i]]], a[[columns[j]]]) == 60L))
}
x <- simulate_validation_community(a[1L, ])
stopifnot(identical(x, simulate_validation_community(a[1L, ])),
          !identical(x, simulate_validation_community(b[1L, ])),
          all(rowSums(x$community) > 0L))
o <- select_informative(x, 4102)
stopifnot(identical(sort(unique(o$orders)), o$orders),
          all(o$orders %in% c(2L, 3L, o$maximum)),
          all(o$orders %in% o$profile$order[which(o$profile$informative)]),
          o$maximum == max(o$profile$order[which(o$profile$informative)]))
draw <- function(m) withr::with_seed(789L, multisite:::uniform_model_sets_cpp(80L, 3L, m))
stopifnot(identical(draw(64L), draw(128L)[seq_len(64L), , drop = FALSE]))
d <- data.frame(order = c(2L, 3L, 9L), maximum_order = 3L)
q <- role_rows(d)
stopifnot(nrow(q) == 3L, sum(q$order == 3L) == 2L,
          q$order[q$role == "Maximum informative"] == 3L)
r <- data.frame(key = "full", role = "Order 3", scenario = rep("S01", 4L),
  outcome = c("random", "random", "exact", "storage_unresolved"), fits = c(10L, 10L, 1L, NA_integer_),
  successes = c(9L, 10L, 1L, NA_integer_), budget = 100L)
z <- community_reliability(r)
stopifnot(isTRUE(all.equal(z$random_recovery, .95)), z$exact_communities == 1L,
  z$unassessed_communities == 1L, isTRUE(all.equal(z$recovery_if_unassessed_fail, 19 / 30)))
message("Design, order selection, nested RNG and unresolved-case accounting checks passed.")
