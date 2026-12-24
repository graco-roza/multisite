.gdum_use_compact <- function(environment, groups) {
  .gdum_use_compact_shape(groups, ncol(environment), nrow(environment))
}

.gdum_use_compact_shape <- function(groups, n_predictors, n_sites) {
  # Switch when group-by-predictor storage dominates a reusable site-pair
  # table. These dimensions select a representation for the same fit.
  is.finite(groups) && n_predictors * as.double(groups) >= 1e7 &&
    choose(n_sites, 2) * 3 * n_predictors <= 2e7
}

.gdum_prepare_position <- function(environment, idx, distance, reference, position) {
  compact <- .gdum_use_compact(environment, nrow(idx))
  initial <- if (compact) idx[1L, , drop = FALSE] else idx
  base <- msgdum_design(environment, initial, dist_matrix = distance, reference = reference,
    dist_range = if (!is.null(distance) && is.null(reference)) .pair_distance_range(distance))
  design <- msgdum_position_design(base, environment, position)
  if (compact) {
    base <- base[c("environment_basis", "dist_basis", "dist_range")]
    design <- .gdum_compact_design(design, base, environment, distance, idx)
  }
  list(base = base, design = design)
}

.gdum_group_response <- function(community, idx, component) {
  n <- nrow(idx)
  batch <- max(1L, 2000000L %/% ncol(idx))
  if (n <= batch) return(msgdum_response(community, idx, component))
  out <- list(y = numeric(n), trials = numeric(n), keep = logical(n))
  for (start in seq.int(1L, n, by = batch)) {
    rows <- seq.int(start, min(n, start + batch - 1L))
    result <- msgdum_response(community, idx[rows, , drop = FALSE], component)
    out$y[rows] <- result$y
    out$trials[rows] <- result$trials
    out$keep[rows] <- result$keep
  }
  out
}

.gdum_compact_design <- function(template, base, environment, distance, idx) {
  pairs <- gdum_pairs_cpp(nrow(environment))
  pair <- msgdum_design(environment, pairs, reference = base)$Xdir
  ids <- seq_len(nrow(environment))
  site_base <- msgdum_design(environment, cbind(ids, ids), reference = base)
  site <- msgdum_position_design(site_base, environment, template$position)$pos
  geo <- if (is.null(distance)) numeric() else {
    (meanpair_dist_cpp(distance, pairs) - template$dist_range[1L]) /
      max(diff(template$dist_range), 1e-12)
  }
  layout <- .position_layout(template, TRUE)
  structure(list(idx = idx, terms = list(pair = t(pair), site = t(site), distance = geo),
    template = template, parameter_names = colnames(layout$X), nonnegative = layout$dir,
    basis = template$basis, dist_basis = template$dist_basis, dist_range = template$dist_range,
    vars = template$vars, position = template$position, order = ncol(idx),
    environment = environment, distance = distance, reference = base),
    class = c("ugdm_compact_position_design", "ugdm_position_design"))
}

.gdum_materialize <- function(design) {
  if (!inherits(design, "ugdm_compact_position_design")) return(design)
  base <- msgdum_design(design$environment, design$idx, dist_matrix = design$distance,
                       reference = design$reference)
  msgdum_position_design(base, design$environment, design$position)
}

.gdum_stream_input <- function(design) c(list(idx = design$idx), design$terms)

.gdum_stream_predict <- function(design, b, type = "response") {
  mode <- if (type == "link") 1L else 2L
  gdum_stream_score_cpp(.gdum_stream_input(design), unname(b), numeric(), numeric(), mode)$prediction
}

.gdum_stream_fit <- function(design, y, trials, sampling_weights, ridge, start = NULL,
                             assessment = TRUE) {
  w <- .model_weights(length(y), trials, sampling_weights = sampling_weights)
  w <- w / sum(w)
  mu0 <- max(min(sum(w * y), 1 - 1e-10), 1e-10)
  any_weight <- which(w > 0)[1L]
  constant <- all(y[w > 0] == y[any_weight])
  initial <- c(stats::qlogis(mu0), rep(0, length(design$parameter_names) - 1L))
  input <- .gdum_stream_input(design)
  penalty <- diag(c(0, rep(ridge, length(initial) - 1L)))
  if (constant) {
    b <- initial
    convergence <- TRUE
    gradient <- 0
  } else {
    scale_info <- gdum_stream_scale_cpp(input, w)
    centre <- scale_info$centre
    scale <- scale_info$scale
    P <- diag(penalty) / scale^2
    raw <- function(z) {
      b <- z / scale
      b[1L] <- b[1L] - sum(centre * b)
      b
    }
    candidate <- NULL
    result <- NULL
    update <- function(z) {
      if (!identical(z, candidate)) {
        result <<- gdum_stream_score_cpp(input, raw(z), y, w)
        candidate <<- z * 1
      }
      result
    }
    fn <- function(z) update(z)$loss + sum(P * z^2) / 2
    gr <- function(z) {
      score <- update(z)$score
      (score - centre * score[1L]) / scale + P * z
    }
    lower <- rep(-Inf, length(initial))
    lower[design$nonnegative] <- 0
    if (!is.null(start)) {
      initial <- unname(start$coef)
      initial <- c(sum(initial * c(1, centre[-1L])), initial[-1L] * scale[-1L])
    }
    opt <- stats::optim(pmax(initial, lower), fn, gr, method = "L-BFGS-B",
      lower = lower, control = list(maxit = 1200L, factr = 1e3, pgtol = 1e-9))
    g <- gr(opt$par)
    active <- which(is.finite(lower) & opt$par <= lower + 1e-8)
    g[active] <- pmin(g[active], 0)
    gradient <- max(abs(g))
    b <- raw(opt$par)
    convergence <- opt$convergence == 0L && gradient <= 1e-5
  }
  null <- deviance <- NA_real_
  if (assessment) {
    null <- .binom_dev(y, rep(mu0, length(y)), w)
    deviance <- if (constant) null else .binom_dev(y, .gdum_stream_predict(design, b), w)
  }
  strengths <- c(spread_smooth = 0, position_smooth = 0, ridge = ridge, spread_null = 0, position_null = 0)
  structure(list(coef = stats::setNames(b, design$parameter_names), converged = convergence,
    deviance = deviance, null_deviance = null, projected_gradient = gradient, constant = constant,
    D2 = if (assessment && !constant && null > 1e-15) 1 - deviance / null else NA_real_,
    strengths = strengths, penalty = penalty, vars = design$vars, penalty_scale = "native",
    nd = length(design$nonnegative), has_distance = length(design$terms$distance) > 0L,
    basis = design$basis, order = design$order,
    dist_basis = if (!is.null(design$dist_basis)) attributes(design$dist_basis)[c("degree", "knots", "Boundary.knots", "intercept")],
    dist_range = design$dist_range, position = design$position), class = "ugdm_position_fit")
}
