# Shared input step: the three user tables become the internal observation object (internal).
# community: site, time and species columns; predictors: site, time and variable columns, matched by site and time.
.st_input <- function(community, predictors, site, time, abundance) {
  stopifnot(is.data.frame(community), all(c(site, time) %in% names(community)))
  rec <- data.frame(site = as.character(community[[site]]), time = community[[time]], available = 1L)
  X <- as.matrix(community[, setdiff(names(community), c(site, time)), drop = FALSE]); if (!is.numeric(X)) stop("Species columns must be numeric.")
  if (anyNA(X) || any(X < 0)) stop("Species columns must be non-negative with no missing values.")
  keep <- rowSums(X) > 0; if (!all(keep)) { warning(sum(!keep), " empty communities dropped."); rec <- rec[keep, ]; X <- X[keep, , drop = FALSE] }
  binary <- all(X %in% 0:1); A <- if (abundance) X; X <- (X > 0) * 1L
  E <- NULL
  if (!is.null(predictors)) {
    stopifnot(is.data.frame(predictors), all(c(site, time) %in% names(predictors)))
    m <- match(paste(rec$site, rec$time), paste(predictors[[site]], predictors[[time]]))
    if (all(is.na(m))) stop("No site-dates of `community` found in `predictors`.")
    E <- as.matrix(predictors[m, setdiff(names(predictors), c(site, time)), drop = FALSE]); rownames(E) <- NULL
  }
  p <- .zst_input(rec, incidence = X, abundance = A, env = E); if (is.null(E)) p$env <- matrix(numeric(), nrow(p$x), 0L)
  list(p = p, binary = binary)
}
