.st_cb <- function(x) if (inherits(x, "st_model")) x$combinations else x

#' Split patterns for cross-validating an st_model
#'
#' A split pattern is a list of splits over the **communities** (rows of the study, site-dates). Each split is `list(train = <obs>, test = <obs>)`, or just the test observations
#' (the training set is then the rest). These helpers build the common patterns; splits from any other package (for example blockCV or rsample) work too
#' once converted to row indices of the study's communities.
#'
#' @md
#' @param x An `st_model` or `st_combinations` object.
#' @param k Number of blocks.
#' @param blocks `st_split_blocks()` only: optional named vector of block memberships, one per site (for example from blockCV). Otherwise k-means blocks are built
#'   on the first `lonlat` or `xy` space table, or on the first two eigenvectors.
#' @param forward `st_split_years()` only: if `TRUE`, each split trains only on earlier years.
#' @param seed Random seed for the k-means blocks.
#' @return A list of `list(train, test)` index vectors.
#' @seealso [st_cv()]
#' @export
st_split_blocks <- function(x, k = 3L, blocks = NULL, seed = 8L) {
  cb <- .st_cb(x); site <- cb$p$records$site
  if (is.null(blocks)) {
    t <- Filter(function(t) t$type %in% c("lonlat", "xy"), cb$space); t <- if (length(t)) t[[1]]$x else { e <- Filter(function(t) t$type == "eigenvectors", cb$space); if (!length(e)) stop("No coordinates to build blocks from: supply `blocks`."); e[[1]]$x[, 1:2] }
    set.seed(seed); blocks <- setNames(stats::kmeans(scale(t), centers = k, nstart = 10)$cluster, cb$p$sites)
  }
  b <- blocks[as.character(site)]; if (anyNA(b)) stop("Every site needs a block.")
  lapply(split(seq_along(site), b), function(te) list(train = setdiff(seq_along(site), te), test = te))
}
#' @rdname st_split_blocks
#' @export
st_split_years <- function(x, k = 3L, forward = FALSE) {
  cb <- .st_cb(x); time <- cb$p$records$time; dates <- sort(unique(time)); k <- min(k, floor(length(dates) / 2L))
  if (k < 2L) stop("Too few years.")
  g <- split(dates, cut(seq_along(dates), k, labels = FALSE)); if (forward) g <- g[-1L]
  lapply(g, function(d) list(train = which(if (forward) time < min(d) else !time %in% d), test = which(time %in% d)))
}

#' Cross-validated R2 of an st_model
#'
#' Refits the model on each split's training communities (basis and coefficients included) using only combinations whose communities all lie in the training set, and
#' scores it on combinations whose communities all lie in the test set. Combinations that mix training and test communities are discarded. R2 is 1 - SSE/SST within each
#' comparison class against the training mean of that class; `overall` averages the classes.
#'
#' @md
#' @param model An `st_model`.
#' @param splits A split pattern: see [st_split_blocks()].
#' @param drop Feature groups (predictor names, or `"space"`) removed from the refits.
#' @param min_combinations Splits with fewer training or test combinations are skipped.
#' @return `st_cv()`, `st_cv_blocks()` and `st_cv_years()` return an object of class `st_cv` with `r2` (mean over splits, by class), `splits` (per split) and `drop`.
#'   `st_cv_predictor()` returns a data frame with the R2 without each feature group, the full R2 and their difference (`loss`).
#' @export
st_cv <- function(model, splits, drop = NULL, min_combinations = 20L) {
  stopifnot(inherits(model, "st_model")); cb <- model$combinations; n <- nrow(cb$p$x); spec <- model$spec
  groups <- setdiff(model$groups, drop); if (!is.null(drop) && !all(drop %in% model$groups)) stop("Unknown group(s): ", paste(setdiff(drop, model$groups), collapse = ", "))
  inside <- function(obs) rowSums(matrix(!cb$idx %in% obs, nrow(cb$idx))) == 0L
  out <- do.call(rbind, lapply(seq_along(splits), function(k) {
    s <- splits[[k]]; if (!is.list(s)) s <- list(train = setdiff(seq_len(n), s), test = s)
    tr <- which(inside(s$train)); te <- which(inside(s$test))
    if (length(tr) < min_combinations || length(te) < min_combinations) return(NULL)
    f <- .st_fit(cb, spec, tr, s$train, model$lambda, groups); mu <- .st_predict(cb, spec, f, te)
    r <- .st_r2(cb$y[te], mu, cb$class[te], f$ref)
    data.frame(split = names(splits)[k] %||% k, class = names(r), n_train = length(tr), n_test = length(te), r2 = as.vector(r), row.names = NULL)
  }))
  if (is.null(out)) stop("No split had enough combinations inside its training and test communities.")
  structure(list(r2 = stats::aggregate(r2 ~ class, out, mean), splits = out, drop = drop), class = "st_cv")
}
`%||%` <- function(a, b) if (is.null(a)) b else a
#' @rdname st_cv
#' @param k Number of blocks.
#' @param blocks Optional site-to-block vector, see [st_split_blocks()].
#' @param forward Train only on earlier years.
#' @export
st_cv_blocks <- function(model, k = 3L, blocks = NULL, drop = NULL) st_cv(model, st_split_blocks(model, k, blocks), drop)
#' @rdname st_cv
#' @export
st_cv_years <- function(model, k = 3L, forward = FALSE, drop = NULL) st_cv(model, st_split_years(model, k, forward), drop)
#' @rdname st_cv
#' @export
st_cv_predictor <- function(model, splits = NULL) {
  if (is.null(splits)) { n <- nrow(model$combinations$p$x); splits <- list(all = list(train = seq_len(n), test = seq_len(n))) }
  full <- st_cv(model, splits)$r2
  do.call(rbind, lapply(model$groups, function(g) {
    r <- st_cv(model, splits, drop = g)$r2
    data.frame(dropped = g, class = r$class, r2_without = r$r2, r2_full = full$r2[match(r$class, full$class)], loss = full$r2[match(r$class, full$class)] - r$r2)
  }))
}
#' @rdname st_cv
#' @param x An `st_cv` object.
#' @param ... Unused.
#' @export
print.st_cv <- function(x, ...) { cat("Cross-validated R2", if (!is.null(x$drop)) paste("(without", paste(x$drop, collapse = ", "), ")"), "\n"); print(x$r2, row.names = FALSE); invisible(x) }
