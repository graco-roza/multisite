# Parse the formula. Terms: predictor, spread(predictor), position(predictor), space(name, k), where `name` is "none" or a name in combinations$space; with no space() term all supplied space tables are used.
.st_spec <- function(formula, env, available = character(), groups = c("position", "spread"), allowed = c("position", "spread")) {
  vars <- colnames(env)
  tt <- stats::terms(formula, data = as.data.frame(matrix(0, 1L, length(vars), dimnames = list(NULL, vars))))
  if (any(attr(tt, "order") > 1L)) stop("Interactions are not supported.")
  use <- list(); space <- list()
  space_fn <- function(name = "space", k = NULL) list(name = if (is.character(substitute(name))) name else deparse(substitute(name)), k = k)
  for (lab in attr(tt, "term.labels")) {
    e <- str2lang(lab)
    if (is.name(e)) { v <- as.character(e); use[[v]] <- union(use[[v]], groups); next }
    f <- as.character(e[[1]])
    if (f %in% allowed) { v <- as.character(e[[2]]); use[[v]] <- union(use[[v]], f) }
    else if (f == "space") { s <- eval(e, list(space = space_fn)); space[[length(space) + 1L]] <- s }
    else stop("Unknown term: ", lab)
  }
  bad <- setdiff(names(use), vars); if (length(bad)) stop("Not in the study's env: ", paste(bad, collapse = ", "))
  if (!length(space)) space <- lapply(available, function(n) list(name = n, k = NULL))
  badspace <- setdiff(vapply(space, `[[`, "", "name"), c("none", available))
  if (length(badspace)) stop("Unknown space term(s): ", paste(badspace, collapse = ", "), ". Supply them through st_combinations(space = , space.type = ).")
  list(use = use, space = Filter(function(s) s$name != "none", space))
}

# Spatial spread columns for combinations idx, from the space tables named in the formula: log distance (lonlat, xy, distance) or the mean absolute difference of
# user-supplied eigenvectors among the combined communities.
.st_space_cols <- function(cb, idx, spec) {
  key <- .zst_keys(cb$p); cols <- list(); pr <- utils::combn(ncol(idx), 2L)
  for (s in spec$space) {
    t <- cb$space[[s$name]]; V <- t$x
    if (t$type %in% c("lonlat", "xy")) {
      xy <- V; rownames(xy) <- cb$p$sites
      cols[[s$name]] <- log1p(.zst_configuration(cb$p, idx, xy, if (t$type == "lonlat") "haversine" else "euclidean")$G)
    } else if (t$type == "distance") {
      cols[[s$name]] <- log1p(Reduce(`+`, lapply(seq_len(ncol(pr)), function(j) V[cbind(key$site[idx[, pr[1, j]]], key$site[idx[, pr[2, j]]])])) / ncol(pr))
    } else {
      if (!is.null(s$k)) V <- V[, seq_len(min(s$k, ncol(V))), drop = FALSE]
      sp <- Reduce(`+`, lapply(seq_len(ncol(pr)), function(j) abs(V[key$site[idx[, pr[1, j]]], , drop = FALSE] - V[key$site[idx[, pr[2, j]]], , drop = FALSE]))) / ncol(pr)
      cols <- c(cols, setNames(lapply(seq_len(ncol(V)), function(j) sp[, j]), colnames(V)))
    }
  }
  if (length(cols)) { m <- do.call(cbind, cols); colnames(m) <- paste0("space:", names(cols)); m }
}

.st_r2 <- function(y, mu, class, ref) {
  r <- vapply(levels(droplevels(class)), function(k) { i <- class == k & is.finite(y) & is.finite(mu); 1 - sum((y[i] - mu[i])^2) / sum((y[i] - ref[k])^2) }, 0)
  c(r, overall = mean(r))
}
.st_ref <- function(y, class) tapply(y, droplevels(class), mean, na.rm = TRUE)

# Fit on combinations `rows` whose communities all lie in `obs`; `groups` selects feature groups (default all).
.st_fit <- function(cb, spec, rows, obs, lambda, groups = NULL) {
  p <- cb$p; basis <- .zst_basis(p, obs, names(spec$use))
  d <- .st_design(cb, spec, basis, rows)
  fit <- .zst_fit(list(y = cb$y[rows], class = cb$class[rows], natural = cb$natural), d, lambda, .st_cols(d, spec, groups), "balanced", penalty_free = d$columns$name[d$columns$group == "nuisance"])
  list(fit = fit, basis = basis, ref = .st_ref(cb$y[rows][.zst_valid(list(y = cb$y[rows]), d)], cb$class[rows][.zst_valid(list(y = cb$y[rows]), d)]))
}
.st_design <- function(cb, spec, basis, rows) {
  idx <- cb$idx[rows, , drop = FALSE]
  d <- .zst_design(cb$p, idx, basis, curvature = TRUE, lag_by_type = TRUE)
  s <- .st_space_cols(cb, idx, spec)
  if (!is.null(s)) { d$x <- cbind(d$x, s); d$columns <- rbind(d$columns, data.frame(name = colnames(s), predictor = "space", group = "spread")) }
  d
}
.st_cols <- function(d, spec, groups = NULL) {
  cc <- d$columns
  ok <- vapply(seq_len(nrow(cc)), function(i) cc$group[i] == "nuisance" || cc$predictor[i] == "space" || cc$group[i] %in% spec$use[[cc$predictor[i]]], TRUE)
  if (!is.null(groups)) ok <- ok & (cc$group == "nuisance" | cc$predictor %in% groups)
  cc$name[ok]
}
.st_predict <- function(cb, spec, f, rows) {
  d <- .st_design(cb, spec, f$basis, rows); .zst_predict(f$fit, d)
}

#' Fit the joint model to a set of zeta combinations
#'
#' Step 2 of `st_combinations()` -> `st_model()` -> `st_cv()`. The object stores the data, the combinations, the basis and the fit, so it can be handed to the CV functions in st_cv.R.
#'
#' @md
#' @param formula One-sided. Predictors are the columns of the `predictors` table given to `st_combinations()`; `.` means all of them.
#'   * `temperature`: position and spread (the default for every predictor).
#'   * `spread(temperature)`: spread only (differences among the combined communities).
#'   * `position(temperature)`: position only (where the combination sits along the gradient, including curvature).
#'   * `space(name, k)`: a space table given to `st_combinations(space = , space.type = )`, spread only (never position). Coordinates and distance matrices enter as
#'     log distance, eigenvectors (dbMEM, AEM...) as their spread; `k` keeps the first `k` eigenvectors. With no `space()` term every supplied table is used;
#'     `space(none)` drops space. Several terms can be combined, e.g. `~ . + space(coords) + space(dbmem, k = 3)`.
#'
#'   The time lag and comparison-type terms are always in the model. Interactions are not supported.
#' @param combinations An `st_combinations` object.
#' @param lambda Ridge penalty of the class-balanced fractional-logistic fit. Default `0`: no penalty. A penalty shrinks the coefficients of the predictors and space terms
#'   toward zero (the intercept and the nuisance terms, i.e. time lag and comparison type, are never penalised), which stabilises the fit when there are many or collinear columns (several predictors, curvature, eigenvectors) or few sites. It is a
#'   property of the dataset, so choose it with [st_tune_lambda()], which returns one value per dataset by cross-validation, and pass the result here: `lambda = st_tune_lambda(formula, combinations)`.
#'   A plain number or an `st_lambda` object is accepted.
#' @return An object of class `st_model` with the formula, the combinations, the coefficients, fitted values and in-sample R2.
#'   R2 is 1 - SSE/SST within each comparison class against the class mean of the fitting data; `overall` averages the classes.
#' @export
st_model <- function(formula = ~ ., combinations, lambda = 0) {
  if (inherits(lambda, "st_lambda")) lambda <- lambda$lambda
  if (!is.numeric(lambda) || length(lambda) != 1L || !is.finite(lambda) || lambda < 0) stop("`lambda` must be one non-negative number or an st_lambda object.")
  cb <- combinations; stopifnot(inherits(cb, "st_combinations"))
  spec <- .st_spec(formula, cb$p$env, names(cb$space))
  rows <- seq_len(nrow(cb$idx)); f <- .st_fit(cb, spec, rows, seq_len(nrow(cb$p$x)), lambda)
  mu <- .st_predict(cb, spec, f, rows)
  if (isTRUE(f$fit$total$convergence != 0L)) warning("The optimiser did not converge; try a ridge penalty, e.g. lambda = st_tune_lambda(formula, combinations).", call. = FALSE)
  groups <- c(names(spec$use), if (length(spec$space)) "space")
  structure(list(formula = formula, spec = spec, combinations = cb, lambda = lambda, groups = groups, fit = f,
                 coefficients = .zst_coefficients(f$fit), fitted = mu, r2 = .st_r2(cb$y, mu, cb$class, f$ref)), class = "st_model")
}
#' @rdname st_model
#' @param x An `st_model` object.
#' @param ... Unused.
#' @export
print.st_model <- function(x, ...) {
  cat("st_model:", deparse(x$formula), "| q =", x$combinations$q, "|", nrow(x$combinations$idx), "combinations\nIn-sample R2:\n"); print(round(x$r2, 3)); invisible(x)
}
