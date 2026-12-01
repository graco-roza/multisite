#' Which predictors explain spatial, temporal and spatio-temporal differences
#'
#' One joint model describes all comparisons at once: spatial (same date, different sites), temporal (same site, different dates) and mixed (both differ).
#' `st_partition()` splits its in-sample explained variation (R2, within each comparison class) among the predictors, and among space when the model has a space term,
#' with Shapley values: every predictor is added to every subset of the others, the joint model is refitted, and the gain in R2 is averaged. The shares in a class sum
#' to the R2 the predictors and space add over the nuisance terms (time lag and comparison type) in that class.
#'
#' A predictor with a share in the spatial and temporal classes explains both. A predictor that does not vary in time (elevation) cannot explain how a site changes, but can still
#' take a temporal share through its position, i.e. where along the gradient the site sits. A share can be negative when a predictor improves the fit of one class and worsens another's, since one set of coefficients serves all classes. Nothing is held out. With more than `exact` groups the Shapley values are averaged over `draws` random orderings.
#'
#' @md
#' @param model An `st_model`.
#' @param exact Largest number of groups for which all subsets are evaluated (`2^k` refits). Default 8.
#' @param draws Random orderings used above `exact` groups.
#' @param seed Seed for the random orderings.
#' @return An object of class `st_partition`: `table` (group, class, `R2` contribution, `share` of the class's explained R2), `R2` (nuisance-only and full R2 per class) and `wide` (R2 contributions, one row per group, one column per class).
#' @examples
#' \dontrun{
#' cb <- st_combinations(comm, pred, space = xy)
#' m <- st_model(~ ., cb)
#' st_partition(m)
#' }
#' @export
st_partition <- function(model, exact = 8L, draws = 200L, seed = 1L) {
  stopifnot(inherits(model, "st_model"))
  cb <- model$combinations; spec <- model$spec; groups <- model$groups; k <- length(groups)
  rows <- seq_len(nrow(cb$idx)); obs <- seq_len(nrow(cb$p$x)); cls <- levels(droplevels(cb$class))
  cache <- new.env()
  val <- function(s) {
    key <- paste0("k:", paste(sort(s), collapse = "|")); if (!is.null(cache[[key]])) return(cache[[key]])
    f <- .st_fit(cb, spec, rows, obs, model$lambda, groups = s); r <- .st_r2(cb$y, .st_predict(cb, spec, f, rows), cb$class, f$ref)[cls]
    cache[[key]] <- r; r
  }
  v0 <- val(character()); v1 <- val(groups); phi <- matrix(0, k, length(cls), dimnames = list(groups, cls))
  if (k <= exact) {
    masks <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), k))); colnames(masks) <- groups
    for (g in groups) { others <- setdiff(groups, g)
      for (i in which(!masks[, g])) { s <- groups[masks[i, ]]; n <- length(s); w <- factorial(n) * factorial(k - n - 1) / factorial(k); phi[g, ] <- phi[g, ] + w * (val(c(s, g)) - val(s)) } }
  } else {
    set.seed(seed)
    for (b in seq_len(draws)) { o <- sample(groups); s <- character(); prev <- v0
      for (g in o) { s <- c(s, g); cur <- val(s); phi[g, ] <- phi[g, ] + (cur - prev) / draws; prev <- cur } }
  }
  tab <- data.frame(group = rep(groups, times = length(cls)), class = rep(cls, each = k), R2 = as.vector(phi), stringsAsFactors = FALSE)
  tot <- colSums(phi); tab$share <- tab$R2 / tot[tab$class]
  structure(list(table = tab, R2 = rbind(nuisance = v0, full = v1), wide = as.data.frame(phi), exact = k <= exact), class = "st_partition")
}
#' @export
print.st_partition <- function(x, ...) {
  cat("st_partition: Shapley partition of the in-sample R2 within each comparison class", if (!x$exact) "(sampled orderings)", "\n")
  print(round(x$R2, 3)); cat("\nR2 added by each predictor group (shares sum to the full-minus-nuisance R2 in each class):\n"); print(round(x$wide, 3)); invisible(x)
}
