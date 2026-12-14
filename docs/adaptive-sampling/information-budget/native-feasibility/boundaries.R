# Rscript boundaries.R
library(multisite)
ms <- asNamespace("multisite")
checked <- function(expr) tryCatch({
  force(expr)
  "accepted"
}, error = function(e) conditionMessage(e))

int_max <- .Machine$integer.max
orders <- c(2L, 3L, 5L, 8L, 12L, 39L)
guards <- do.call(rbind, lapply(orders, function(k) {
  limit <- int_max %/% k
  at <- checked(ms$.coverage_check_size(limit, k))
  beyond <- checked(ms$.coverage_check_size(limit + 1, k))
  stopifnot(identical(at, "accepted"), grepl("supported set matrix size", beyond, fixed = TRUE))
  data.frame(order = k, at_rows = limit, at_cells = as.double(limit) * k,
             above_rows = limit + 1, above_cells = as.double(limit + 1) * k,
             above_status = beyond)
}))
write.csv(guards, stdout(), row.names = FALSE)

sim <- simulate_metacommunity(80, 35, seed = 41)
rows <- checked(msgdum(sim$comm, sim$env, order = 3, n_sets = as.double(int_max) + 1,
                      sampling = "random", ridge = 0))
exact <- checked(ms$.msgdum_sets(sim$comm, 12L, "exact", n_sets = 1L))
native <- checked(ms$uniform_model_sets_cpp(80L, 3L, -1L))
stopifnot(rows != "accepted", grepl("too many groups", exact, fixed = TRUE), native != "accepted")

# Native round trip for a safely sized matrix with a known nested prefix.
draw <- function(m) withr::with_seed(95, ms$uniform_model_sets_cpp(80L, 12L, m))
small <- draw(10000L)
large <- draw(10001L)
stopifnot(identical(dim(large), c(10001L, 12L)),
          identical(small, large[seq_len(10000L), , drop = FALSE]),
          all(small >= 1L & small <= 80L),
          all(apply(small, 1, anyDuplicated) == 0L))
exact_small <- ms$coverage_enumerate_cpp(7L, 3L, choose(7, 3))
stopifnot(identical(exact_small, t(combn(7L, 3L))))
message("Public random row limit: ", rows)
message("Public exact cell limit: ", exact)
message("Native invalid dimension: ", native)
message("Native uniform prefix and exact enumeration checks passed.")

# Exercise two adjacent R matrix representations without materialising a
# multi-gigabyte allocation. Run this with R_MAX_VSIZE=512M on 64-bit R.
if (.Machine$sizeof.pointer >= 8L && Sys.getenv("R_MAX_VSIZE") == "512M") {
  x <- seq.int(-1073741824L, 1073741823L)
  dim(x) <- c(2L, 1073741824L)
  stopifnot(is.integer(x), length(x) == as.double(int_max) + 1,
            x[2L, 1073741824L] == 1073741823L)
  message("R long integer matrix read beyond INT_MAX cells succeeded (ALTREP).")
  at_native_rows <- checked(suppressWarnings(ms$uniform_model_sets_cpp(2L, 2L, as.double(int_max))))
  above_native_rows <- checked(suppressWarnings(
    ms$uniform_model_sets_cpp(2L, 2L, as.double(int_max) + 1)))
  stopifnot(grepl("vector memory limit", at_native_rows, fixed = TRUE),
            grepl("negative extents", above_native_rows, fixed = TRUE))
  message("Native INT_MAX rows reached the controlled allocation limit: ", at_native_rows)
  message("Native INT_MAX + 1 rows failed as an invalid extent: ", above_native_rows)
} else {
  message("Long integer matrix probe requires 64-bit R with R_MAX_VSIZE=512M.")
}
