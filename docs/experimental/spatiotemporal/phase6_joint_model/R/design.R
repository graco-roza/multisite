# Native basis fitted on distinct training observations with complete predictors.
st6_basis <- function(p, obs, predictors = colnames(p$env)) {
  E <- p$env[obs, predictors, drop = FALSE]
  vars <- predictors[vapply(predictors, function(v) length(unique(E[is.finite(E[, v]), v])) >= 4L, logical(1))]
  repeat {
    if (!length(vars)) break
    rows <- obs[rowSums(!is.finite(p$env[obs, vars, drop = FALSE])) == 0]
    if (all(vapply(vars, function(v) length(unique(p$env[rows, v])) >= 4L, logical(1)))) break
    vars <- vars[-which.max(colSums(!is.finite(p$env[obs, vars, drop = FALSE])))]
  }
  warned <- character()
  native <- if (length(vars)) withCallingHandlers(
    zetaGDUM::ugdm_design(p$env[rows, vars, drop = FALSE], matrix(1:2, 1))$environment_basis,
    warning = function(w) { warned <<- c(warned, conditionMessage(w)); invokeRestart("muffleWarning") })
  list(native = native, vars = vars, unsupported = setdiff(predictors, vars), warnings = warned)
}

.st6_spline <- function(basis, v, x) {
  ref <- basis$native
  j <- match(v, basis$vars)
  z <- (x - ref$center[[v]]) / ref$scale[[v]]
  knot <- attr(ref$splines[[j]], "Boundary.knots")
  out <- matrix(NA_real_, length(z), 3L)
  ok <- is.finite(z)
  if (any(ok)) out[ok, ] <- stats::predict(ref$splines[[j]], pmin(pmax(z[ok], knot[1]), knot[2]))[, 1:3]
  list(z = z, B = out, outside = ok & (z < knot[1] | z > knot[2]))
}

# Joint design over arbitrary site-time observations, shared by all comparison types.
st6_design <- function(p, idx, basis, time_ref = 1, coords = NULL, geo = "euclidean", geo_ref = 1,
                       deviations = FALSE, config = NULL, curvature = FALSE, lag_by_type = FALSE) {
  if (any(!is.finite(c(time_ref, geo_ref)) | c(time_ref, geo_ref) <= 0)) stop("Use positive references.")
  storage.mode(idx) <- "integer"
  if (is.null(config)) config <- st6_configuration(p, idx, coords, geo)
  n <- nrow(idx)
  vars <- basis$vars
  E <- p$env[, vars, drop = FALSE]
  finite <- if (length(vars)) rowSums(!is.finite(E)) == 0 else rep(TRUE, nrow(p$x))
  missing <- rowSums(matrix(!finite[idx], n)) > 0
  nuisance <- cbind(time = log1p(config$L / time_ref), pi_temporal = config$pi_temporal, pi_mixed = config$pi_mixed)
  # Lag erodes similarity within a site. Comparisons of different sites need their own lag slope.
  if (lag_by_type) nuisance <- cbind(nuisance, time_mixed = log1p(config$L / time_ref) * config$pi_mixed)
  if (!is.null(coords)) nuisance <- cbind(nuisance, space = log1p(config$G / geo_ref))
  columns <- data.frame(name = colnames(nuisance), predictor = "", group = "nuisance")
  env <- matrix(NA_real_, n, 0L)
  extrapolation <- rep(FALSE, n)
  if (length(vars)) {
    env <- matrix(NA_real_, n, 4L * length(vars))
    ids <- which(finite)
    if (any(!missing)) {
      native <- zetaGDUM::ugdm_design(E[ids, , drop = FALSE],
        matrix(match(idx[!missing, ], ids), ncol = ncol(idx)), ref = list(environment_basis = basis$native))
      env[!missing, ] <- do.call(cbind, lapply(seq_along(vars), function(j)
        cbind(native$Xpos[, j], native$Xdir[, 3 * (j - 1) + 1:3, drop = FALSE])))
    }
    colnames(env) <- unlist(lapply(vars, function(v) paste0(v, c(":P", ":S1", ":S2", ":S3"))))
    for (v in vars) extrapolation <- extrapolation |
      rowSums(matrix(.st6_spline(basis, v, p$env[, v])$outside[idx], n)) > 0
    columns <- rbind(columns, data.frame(name = colnames(env), predictor = rep(vars, each = 4),
                                         group = rep(c("position", rep("spread", 3)), length(vars))))
  }
  linear <- env
  if (curvature && length(vars)) {
    # Sum of squared standardized conditions, clamped to the training range like the splines.
    sq <- do.call(cbind, lapply(seq_along(vars), function(j) {
      knot <- attr(basis$native$splines[[j]], "Boundary.knots")
      z <- pmin(pmax(.st6_spline(basis, vars[j], p$env[, vars[j]])$z, knot[1]), knot[2])
      rowSums(matrix(z[idx]^2, n))
    }))
    colnames(sq) <- paste0(vars, ":Q")
    env <- cbind(env, sq)
    columns <- rbind(columns, data.frame(name = colnames(sq), predictor = vars, group = "position"))
  }
  x <- cbind(nuisance, env)
  if (!isFALSE(deviations) && length(vars)) {
    e <- if (identical(deviations, "spread")) linear[, grepl(":S[123]$", colnames(linear)), drop = FALSE] else linear
    dev <- cbind(e * config$pi_temporal, e * config$pi_mixed)
    colnames(dev) <- c(paste0(colnames(e), "|temporal"), paste0(colnames(e), "|mixed"))
    x <- cbind(x, dev)
    columns <- rbind(columns, data.frame(name = colnames(dev), predictor = sub(":.*$", "", colnames(dev)), group = "deviation"))
  }
  list(x = x, columns = columns, missing = missing, extrapolation = extrapolation, config = config,
       unsupported = basis$unsupported)
}

# Additive partition of native spread into spatial, temporal and mixed constituent pairs.
st6_spread_partition <- function(p, idx, basis) {
  key <- st6_keys(p)
  storage.mode(idx) <- "integer"
  setNames(lapply(basis$vars, function(v) {
    s <- st6_spread_cpp(.st6_spline(basis, v, p$env[, v])$B, idx, key$site, key$time)
    array(s, c(nrow(idx), 3L, 3L), dimnames = list(NULL, paste0("S", 1:3), st6_classes))
  }), basis$vars)
}
