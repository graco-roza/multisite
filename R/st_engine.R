# Engine of the spatiotemporal models (internal, not exported): drawing combinations of communities, the design matrix and the penalised fractional-logistic fit.
# Functions are named .zst_*. The ridge penalty can leave columns out (`penalty_free`), and lambda = 0 means no penalty.
.zst_softplus <- function(z) pmax(z,0) + log1p(exp(-abs(z)))

.zst_prepare <- function(x,w) {
  center <- colSums(x*w)
  centered <- sweep(x,2,center)
  scale <- sqrt(colSums(centered^2*w))
  keep <- scale > 1e-10
  X <- cbind(intercept=1,sweep(centered[,keep,drop=FALSE],2,scale[keep],"/"))
  list(X=X,center=center[keep],scale=scale[keep],constant=colnames(x)[!keep],rank=qr(X)$rank)
}

.zst_fractional <- function(X,y,w,lambda,monotonic=FALSE) {
  if(all(y==0) || all(y==1))
    return(list(coef=rep(0,ncol(X)),constant=y[1],convergence=0))
  penalty <- c(0,if(length(lambda)==1L) rep(lambda,ncol(X)-1L) else lambda)
  calc <- function(b,gradient=FALSE) {
    eta <- drop(X%*%b)
    if(gradient) return(drop(crossprod(X,w*(plogis(eta)-y)))+2*penalty*b)
    sum(w*(.zst_softplus(eta)-y*eta)) + sum(penalty*b^2)
  }
  b <- c(qlogis(sum(w*y)),rep(0,ncol(X)-1L))
  if(any(monotonic)) {
    fit <- optim(b,calc,function(b) calc(b,TRUE),method="L-BFGS-B",
                 lower=ifelse(monotonic,0,-Inf),control=list(factr=1e5,maxit=400))
  } else fit <- optim(b,calc,function(b) calc(b,TRUE),method="BFGS",
                      control=list(reltol=1e-10,maxit=400))
  list(coef=fit$par,convergence=fit$convergence)
}

.zst_time <- function(x) {
  if (inherits(x,"POSIXt")) return(as.numeric(x)/86400)
  if (inherits(x,"Date")) return(as.numeric(x))
  x
}

# Community rows and environmental rows align with the records, including unavailable records.
.zst_input <- function(records, incidence = NULL, abundance = NULL, env = NULL) {
  records <- as.data.frame(records)
  if (!all(c("site", "time") %in% names(records))) stop("Supply site and time columns.")
  records$site <- as.character(records$site)
  records$time <- .zst_time(records$time)
  if (!is.numeric(records$time) || any(!is.finite(records$time)) ||
      anyNA(records$site) || any(records$site == "") ||
      anyDuplicated(records[c("site","time")])) stop("Site-time keys must be unique and valid.")
  if (is.null(records$available)) records$available <- TRUE
  if (anyNA(records$available) || !all(records$available %in% c(0,1)))
    stop("Availability must be binary.")
  observed <- which(records$available == 1)
  if (!length(observed)) stop("No observed communities.")
  check <- function(a, binary) {
    a <- as.matrix(a)
    if (nrow(a) != nrow(records) || !ncol(a) ||
        anyDuplicated(colnames(a)) || !(is.numeric(a) || is.logical(a)))
      stop("Invalid aligned community matrix.")
    a <- a[observed,,drop = FALSE]
    if (anyNA(a) || any(!is.finite(a) | a < 0) || (binary && any(!a %in% 0:1)))
      stop("Invalid values in an observed community.")
    a
  }
  if (is.null(incidence) && is.null(abundance)) stop("Supply incidence or abundance.")
  a <- if (!is.null(abundance)) check(abundance, FALSE)
  x <- if (is.null(incidence)) a > 0 else check(incidence, TRUE) > 0
  if (!is.null(a) && (!identical(dim(x),dim(a)) ||
      !identical(colnames(x),colnames(a)) || any(x != (a > 0))))
    stop("Incidence and abundance must identify the same positive occurrences.")
  e <- if (!is.null(env)) {
    e <- as.matrix(env)
    if (!is.numeric(e) || nrow(e) != nrow(records) || is.null(colnames(e)) ||
        anyDuplicated(colnames(e)) || any(colnames(e) == ""))
      stop("Supply named numeric environmental columns aligned to records.")
    e[observed,,drop = FALSE]
  } else matrix(numeric(), length(observed), 0L)
  sites <- sort(unique(records$site))
  times <- sort(unique(records$time))
  index <- matrix(NA_integer_, length(sites), length(times), dimnames = list(sites, times))
  index[cbind(match(records$site[observed],sites),match(records$time[observed],times))] <- seq_along(observed)
  list(records = records[observed,,drop = FALSE], x = x, a = a, env = e,
       sites = sites, times = times, index = index)
}

.zst_classes <- c("spatial", "temporal", "mixed")

.zst_seeded <- function(seed, code) {
  old <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit(if (is.null(old)) rm(list = ".Random.seed", envir = .GlobalEnv)
          else assign(".Random.seed", old, envir = .GlobalEnv), add = TRUE)
  set.seed(seed)
  force(code)
}

# Integer site codes and numeric times for the observed communities, in row order.
.zst_keys <- function(p) list(site = match(p$records$site, p$sites), time = p$records$time)

# Exact sizes of the complete combination space, by configuration.
.zst_counts <- function(p, q = 2L, obs = seq_len(nrow(p$x))) {
  key <- .zst_keys(p)
  spatial <- sum(choose(tabulate(match(key$time[obs], p$times)), q))
  temporal <- sum(choose(tabulate(key$site[obs]), q))
  c(spatial = spatial, temporal = temporal, mixed = choose(length(obs), q) - spatial - temporal)
}

# Configuration of arbitrary combinations of distinct observations.
.zst_configuration <- function(p, idx, coords = NULL, geo = c("euclidean", "haversine")) {
  geo <- match.arg(geo)
  key <- .zst_keys(p)
  storage.mode(idx) <- "integer"
  if (anyNA(idx) || any(idx < 1L | idx > nrow(p$x))) stop("Combinations must index observed communities.")
  xy <- matrix(numeric(), 0L, 2L)
  if (!is.null(coords)) {
    coords <- as.matrix(coords)
    xy <- coords[match(p$records$site, rownames(coords)), , drop = FALSE]
    if (!is.numeric(xy) || anyNA(xy)) stop("Coordinates must be numeric and named by site.")
  }
  z <- as.data.frame(zst_configuration_cpp(idx, key$site, key$time, xy, geo == "haversine"))
  z$class <- factor(ifelse(z$m == 1, "spatial", ifelse(z$k == 1, "temporal", "mixed")), .zst_classes)
  z
}

.zst_lag_ok <- function(time, idx, lag) {
  if (is.null(lag) || !nrow(idx)) return(rep(TRUE, nrow(idx)))
  pr <- utils::combn(ncol(idx), 2)
  Reduce(`&`, lapply(seq_len(ncol(pr)), function(j) {
    d <- abs(time[idx[, pr[1, j]]] - time[idx[, pr[2, j]]])
    d == 0 | (d >= lag[1] & d <= lag[2])
  }))
}

# Combinations of the observation space. `future` requests bridging combinations that contain at
# least one observation flagged FALSE (historical) and at least one flagged TRUE.
.zst_combinations <- function(p, q = 2L, budget = 1000L, classes = .zst_classes, exhaustive = FALSE,
                             obs = seq_len(nrow(p$x)), lag = NULL, future = NULL, seed = 1L,
                             limit = 2e7) {
  if (length(q) != 1L || !is.finite(q) || q < 2 || q != floor(q)) stop("The zeta order must be an integer of at least two.")
  if (length(budget) != 1L || is.na(budget) || budget < 1 || budget != floor(budget)) stop("The budget must be a positive integer or infinite.")
  if (anyDuplicated(obs) || !all(obs %in% seq_len(nrow(p$x)))) stop("Observations must be distinct and observed.")
  if (!is.null(lag) && (length(lag) != 2L || anyNA(lag) || any(lag < 0) || lag[1] > lag[2])) stop("Use an ordered nonnegative lag range.")
  classes <- match.arg(classes, .zst_classes, several.ok = TRUE)
  q <- as.integer(q)
  obs <- as.integer(sort(obs))
  key <- .zst_keys(p)
  counts <- .zst_counts(p, q, obs)
  approximate <- setNames(rep(FALSE, 3L), .zst_classes)
  groups <- list(spatial = split(obs, key$time[obs]), temporal = split(obs, key$site[obs]))
  bridging <- function(i) {
    if (is.null(future)) return(rep(TRUE, nrow(i)))
    f <- rowSums(matrix(future[i], nrow(i)))
    f > 0 & f < ncol(i)
  }
  if (!is.null(future)) {
    sp <- function(ids) choose(length(ids), q) - choose(sum(future[ids]), q) - choose(sum(!future[ids]), q)
    counts["spatial"] <- sum(vapply(groups$spatial, sp, 0))
    counts["temporal"] <- sum(vapply(groups$temporal, sp, 0))
    counts["mixed"] <- sp(obs) - counts["spatial"] - counts["temporal"]
  }
  admissible <- function(i) bridging(i) & .zst_lag_ok(key$time, i, lag)
  pure <- function(i, v) rowSums(matrix(v[i], nrow(i)) != v[i[, 1]]) == 0
  enumerate <- function(class) {
    if (counts[[class]] > limit) stop("Exhaustive enumeration exceeds the limit.")
    if (class != "mixed") {
      z <- do.call(rbind, lapply(groups[[class]], function(g)
        if (length(g) >= q) matrix(g[t(utils::combn(length(g), q))], ncol = q)))
      if (is.null(z)) z <- matrix(0L, 0L, q)
    } else {
      if (choose(length(obs), q) > limit) stop("Exhaustive enumeration exceeds the limit.")
      z <- if (q == 2L) {
        n <- length(obs)
        cbind(rep.int(obs[-n], (n - 1L):1L), obs[sequence((n - 1L):1L, 2L:n)])
      } else matrix(obs[t(utils::combn(length(obs), q))], ncol = q)
      z <- z[!pure(z, key$site) & !pure(z, key$time), , drop = FALSE]
    }
    z[admissible(z), , drop = FALSE]
  }
  draw <- function(class, n) {
    if (class != "mixed") {
      g <- groups[[class]]
      w <- choose(lengths(g), q)
      g <- g[w > 0]; w <- w[w > 0]
      pick <- sample.int(length(g), n, TRUE, w)
      z <- matrix(unlist(lapply(pick, function(j) g[[j]][sample.int(length(g[[j]]), q)])), ncol = q, byrow = TRUE)
    } else {
      # Uniform over distinct sets, because every set has the same number of ordered draws.
      z <- matrix(obs[sample.int(length(obs), n * q, TRUE)], ncol = q)
      dup <- rep(FALSE, n)
      for (a in seq_len(q - 1L)) for (b in (a + 1L):q) dup <- dup | z[, a] == z[, b]
      z <- z[!dup, , drop = FALSE]
      z <- z[!pure(z, key$site) & !pure(z, key$time), , drop = FALSE]
    }
    z
  }
  sample_class <- function(class) {
    got <- list(); n <- 0L; proposed <- 0L; kept <- 0L
    while (n < budget && proposed < 400 * budget + 4000) {
      z <- draw(class, max(64L, min(budget * 4L, 20000L)))
      ok <- admissible(z)
      proposed <- proposed + nrow(z); kept <- kept + sum(ok)
      got[[length(got) + 1L]] <- z[ok, , drop = FALSE]
      n <- n + sum(ok)
    }
    z <- do.call(rbind, got)
    list(z = z[seq_len(min(budget, nrow(z))), , drop = FALSE], rate = kept / max(proposed, 1))
  }
  out <- .zst_seeded(seed, lapply(classes, function(class) {
    if (counts[[class]] < 1) return(list(z = matrix(0L, 0L, q), m = 0, full = TRUE))
    if (exhaustive || !is.finite(budget) ||
        (counts[[class]] <= budget && (class != "mixed" || choose(length(obs), q) <= limit))) {
      z <- enumerate(class)
      return(list(z = z, m = nrow(z), full = TRUE))
    }
    s <- sample_class(class)
    # With lag limits the eligible number is the space size times the acceptance rate.
    m <- counts[[class]]
    if (!is.null(lag)) {
      m <- m * s$rate
      approximate[[class]] <<- TRUE
    }
    list(z = s$z, m = m, full = FALSE)
  }))
  idx <- zst_sort_rows(do.call(rbind, lapply(out, `[[`, "z")))
  drawn <- vapply(out, function(o) nrow(o$z), 0L)
  table <- data.frame(q, class = classes, possible = vapply(out, `[[`, 0, "m"), drawn,
                      exhaustive = vapply(out, `[[`, TRUE, "full"),
                      approximate_count = approximate[classes],
                      natural_weight = vapply(out, `[[`, 0, "m") / pmax(drawn, 1L), row.names = NULL)
  list(idx = idx, class = factor(rep(classes, drawn), .zst_classes), counts = table, q = q)
}

# Balanced: each supported class has equal total weight. Natural: rows weigh M_c / B_c.
.zst_weights <- function(class, weighting = c("balanced", "natural"), natural = NULL,
                        importance = rep(1, length(class))) {
  weighting <- match.arg(weighting)
  if (!length(class) || any(!is.finite(importance) | importance <= 0)) stop("Invalid weights or empty fit.")
  class <- droplevels(class)
  w <- importance / ave(importance, class, FUN = mean)
  w <- if (weighting == "balanced") w / as.numeric(table(class)[as.character(class)])
       else w * natural[as.character(class)]
  w / sum(w)
}


# Native basis fitted on distinct training observations with complete predictors.
.zst_basis <- function(p, obs, predictors = colnames(p$env)) {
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
    ugdm_design(p$env[rows, vars, drop = FALSE], matrix(1:2, 1))$environment_basis,
    warning = function(w) { warned <<- c(warned, conditionMessage(w)); invokeRestart("muffleWarning") })
  list(native = native, vars = vars, unsupported = setdiff(predictors, vars), warnings = warned)
}

.zst_spline <- function(basis, v, x) {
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
.zst_design <- function(p, idx, basis, time_ref = 1, coords = NULL, geo = "euclidean", geo_ref = 1,
                       deviations = FALSE, config = NULL, curvature = FALSE, lag_by_type = FALSE) {
  if (any(!is.finite(c(time_ref, geo_ref)) | c(time_ref, geo_ref) <= 0)) stop("Use positive references.")
  storage.mode(idx) <- "integer"
  if (is.null(config)) config <- .zst_configuration(p, idx, coords, geo)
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
      native <- ugdm_design(E[ids, , drop = FALSE],
        matrix(match(idx[!missing, ], ids), ncol = ncol(idx)), ref = list(environment_basis = basis$native))
      env[!missing, ] <- do.call(cbind, lapply(seq_along(vars), function(j)
        cbind(native$Xpos[, j], native$Xdir[, 3 * (j - 1) + 1:3, drop = FALSE])))
    }
    colnames(env) <- unlist(lapply(vars, function(v) paste0(v, c(":P", ":S1", ":S2", ":S3"))))
    for (v in vars) extrapolation <- extrapolation |
      rowSums(matrix(.zst_spline(basis, v, p$env[, v])$outside[idx], n)) > 0
    columns <- rbind(columns, data.frame(name = colnames(env), predictor = rep(vars, each = 4),
                                         group = rep(c("position", rep("spread", 3)), length(vars))))
  }
  linear <- env
  if (curvature && length(vars)) {
    # Sum of squared standardized conditions, clamped to the training range like the splines.
    sq <- do.call(cbind, lapply(seq_along(vars), function(j) {
      knot <- attr(basis$native$splines[[j]], "Boundary.knots")
      z <- pmin(pmax(.zst_spline(basis, vars[j], p$env[, vars[j]])$z, knot[1]), knot[2])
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

.zst_valid <- function(z, design) which(!design$missing & is.finite(z$y))

# Unified fractional-logistic regression with the Phase V optimizer and penalty.
.zst_fit <- function(z, design, lambda = .01, columns = colnames(design$x),
                    weighting = "balanced", deviation_penalty = 10, penalty_free = character()) {
  if (!is.finite(lambda) || lambda < 0) stop("Use a non-negative ridge penalty.")
  i <- .zst_valid(z, design)
  if (length(i) < 4L) stop("Too few supported combinations.")
  w <- .zst_weights(z$class[i], weighting, z$natural)
  prep <- .zst_prepare(design$x[i, columns, drop = FALSE], w)
  dev <- colnames(prep$X) %in% design$columns$name[design$columns$group == "deviation"]
  prep$shrink <- ifelse(dev, 1 / sqrt(deviation_penalty), 1)[-1]
  prep$X[, -1] <- sweep(prep$X[, -1, drop = FALSE], 2, prep$shrink, "*")
  fit <- .zst_fractional(prep$X, z$y[i], w, ifelse(colnames(prep$X)[-1L] %in% penalty_free, 0, lambda))
  list(total = fit, prep = prep[c("center", "scale", "shrink", "constant", "rank")], lambda = lambda,
       n = length(i), columns = colnames(prep$X), weighting = weighting)
}

.zst_linear <- function(fit, x) {
  a <- x[, names(fit$prep$center), drop = FALSE]
  a <- sweep(sweep(a, 2, fit$prep$center), 2, fit$prep$scale, "/")
  cbind(1, sweep(a, 2, fit$prep$shrink, "*"))
}

.zst_predict <- function(fit, design) {
  X <- .zst_linear(fit, design$x)
  X[design$missing, ] <- NA_real_
  if (!is.null(fit$total$constant)) return(ifelse(design$missing, NA_real_, fit$total$constant))
  plogis(drop(X %*% fit$total$coef))
}

# Coefficients on the original design scale.
.zst_coefficients <- function(fit) if (is.null(fit$total$coef)) NULL else
  setNames(fit$total$coef[-1] * fit$prep$shrink / fit$prep$scale, names(fit$prep$center))

