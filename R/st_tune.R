#' Choose the ridge penalty of an st_model for one dataset
#'
#' Fits the model for each value of `grid`, cross-validates it with [st_cv()] and returns the penalty with the highest held-out R2 (overall, i.e. the mean over the
#' comparison classes). The result is one value per dataset and goes straight into [st_model()]:
#'
#' ```r
#' lam <- st_tune_lambda(~ ., cb)
#' m   <- st_model(~ ., cb, lambda = lam)
#' ```
#'
#' @param formula,combinations As in [st_model()].
#' @param splits A split pattern, see [st_split_blocks()]. Default: blocks of sites when the combinations carry spatial information (a `lonlat`, `xy` or eigenvector table), otherwise blocks of years.
#' @param grid Penalties to try, including `0` (no penalty).
#' @return An object of class `st_lambda`: `lambda` (the chosen value), `table` (mean overall held-out R2 per penalty) and `splits` (how many splits were used).
#' @seealso [st_model()], [st_cv()]
#' @md
#' @export
st_tune_lambda <- function(formula = ~ ., combinations, splits = NULL, grid = c(0, 10^(-4:0))) {
  stopifnot(inherits(combinations, "st_combinations"), is.numeric(grid), all(grid >= 0))
  if (is.null(splits)) splits <- if (length(combinations$space)) st_split_blocks(combinations) else st_split_years(combinations)
  r2 <- vapply(grid, function(l) {
    m <- suppressWarnings(st_model(formula, combinations, lambda = l)); r <- st_cv(m, splits)$r2
    r$r2[r$class == "overall"]
  }, 0)
  structure(list(lambda = grid[which.max(r2)], table = data.frame(lambda = grid, r2 = r2), splits = length(splits)), class = "st_lambda")
}
#' @rdname st_tune_lambda
#' @param x An `st_lambda` object.
#' @param ... Unused.
#' @export
print.st_lambda <- function(x, ...) { cat("Chosen ridge penalty:", x$lambda, "(held-out overall R2 over", x$splits, "splits)\n"); print(x$table, row.names = FALSE); invisible(x) }
