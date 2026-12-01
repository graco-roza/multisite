# Shared input step: the three user tables become the internal observation object (internal).
# community: site, time and species columns; predictors: site, time and variable columns, matched by site and time.
.st_input <- function(community, predictors, site, time, abundance, metacommunity = NULL) {
  stopifnot(is.data.frame(community), all(c(site, time) %in% names(community)))
  rec <- data.frame(site = as.character(community[[site]]), time = community[[time]], available = 1L); mc <- NULL
  if (!is.null(metacommunity)) {
    if (is.character(metacommunity) && length(metacommunity) == 1L && metacommunity %in% names(community)) { rec$meta <- as.character(community[[metacommunity]]); mc <- metacommunity }
    else if (!is.null(names(metacommunity))) { rec$meta <- unname(as.character(metacommunity[rec$site])); if (anyNA(rec$meta)) stop("Every site needs a metacommunity in `metacommunity`.") }
    else stop("`metacommunity` must be the name of a column of `community`, or a vector named by site.")
    if (anyNA(rec$meta) || any(rec$meta == "")) stop("Every community needs a metacommunity.")
    if (any(tapply(rec$meta, rec$site, function(g) length(unique(g))) > 1L)) stop("A site belongs to more than one metacommunity.")
  }
  X <- as.matrix(community[, setdiff(names(community), c(site, time, mc)), drop = FALSE]); if (!is.numeric(X)) stop("Species columns must be numeric.")
  if (anyNA(X) || any(X < 0)) stop("Species columns must be non-negative with no missing values.")
  keep <- rowSums(X) > 0; if (!all(keep)) { warning(sum(!keep), " empty communities dropped."); rec <- rec[keep, , drop = FALSE]; X <- X[keep, , drop = FALSE]; community <- community[keep, , drop = FALSE] }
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
