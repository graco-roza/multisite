.coverage_fraction <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0 || x > 1) {
    stop("`", name, "` must be in (0, 1].", call. = FALSE)
  }
  x
}

.coverage_scalar <- function(x, name, lower, inclusive = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x < lower || (!inclusive && x == lower)) {
    stop("`", name, "` must be finite and ", if (inclusive) "at least " else "greater than ",
         lower, ".", call. = FALSE)
  }
  x
}

.coverage_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop("`", name, "` must be TRUE or FALSE.", call. = FALSE)
  }
  x
}

.coverage_scaling <- function(environment, allow_constant = FALSE) {
  x <- as.matrix(environment)
  if (!is.numeric(x) || nrow(x) < 2L || !ncol(x) || any(!is.finite(x))) {
    stop("Supply finite numeric predictors for at least two sites.", call. = FALSE)
  }
  if (is.null(colnames(x))) colnames(x) <- paste0("X", seq_len(ncol(x)))
  if (anyDuplicated(colnames(x)) || anyNA(colnames(x)) || any(!nzchar(colnames(x)))) {
    stop("Environmental predictors need distinct, nonempty names.", call. = FALSE)
  }
  z <- scale(x)
  centre <- attr(z, "scaled:center")
  s <- attr(z, "scaled:scale")
  keep <- is.finite(s) & s > 0
  if (!any(keep) && !allow_constant) stop("No variable environmental predictors.", call. = FALSE)
  values <- if (any(keep)) z[, keep, drop = FALSE] else
    matrix(0, nrow(x), 1L, dimnames = list(rownames(x), ".constant"))
  list(environment = values, centre = centre, scale = s, retained = keep)
}

.coverage_controls <- function(coverage = .95, tolerance = .25, site_coverage = 1,
    min_sets = 3000L, max_sets = Inf, reference_sets = 100000L,
    growth = 2, stability = .005, patience = 2L, exact_pairwise = TRUE,
    audit_sets = reference_sets) {
  min_sets <- .set_design_integer(min_sets, "min_sets")
  if (!is.numeric(max_sets) || length(max_sets) != 1L || is.na(max_sets) ||
      max_sets < min_sets || max_sets != floor(max_sets)) {
    stop("Supply max_sets as Inf or an integer at least as large as min_sets.", call. = FALSE)
  }
  list(coverage = .coverage_fraction(coverage, "coverage"),
       tolerance = .coverage_scalar(tolerance, "tolerance", 0),
       site_coverage = .coverage_fraction(site_coverage, "site_coverage"),
       min_sets = min_sets, max_sets = max_sets,
       reference_sets = .set_design_integer(reference_sets, "reference_sets"),
       growth = .coverage_scalar(growth, "growth", 1),
       stability = .coverage_scalar(stability, "stability", 0, inclusive = TRUE),
       patience = .set_design_integer(patience, "patience"),
       exact_pairwise = .coverage_flag(exact_pairwise, "exact_pairwise"),
       audit_sets = .set_design_integer(audit_sets, "audit_sets"))
}

.coverage_space <- function(x, sets, distance = NULL, geo_scale = NULL) {
  values <- matrix(0, nrow(sets), 2L * ncol(x))
  for (j in seq_len(ncol(x))) {
    z <- x[, j]
    values[, 2L*j - 1L] <- rowMeans(matrix(z[sets], nrow(sets)))
    values[, 2L*j] <- mean_pair_isp_cpp(matrix(z, ncol = 1L), z, sets)[, 1L]
  }
  colnames(values) <- as.vector(rbind(paste0(colnames(x), "_position"),
                                     paste0(colnames(x), "_spread")))
  if (!is.null(distance)) {
    values <- cbind(values, geographical_spread =
                      (meanpair_dist_cpp(distance, sets) - geo_scale[1L]) / geo_scale[2L])
  }
  values
}

# An orthogonal rotation preserves Euclidean distances. Aligning the
# axes with the sample covariance makes exact tree queries cheaper when
# position and spread features are correlated.
.coverage_search_space <- function(sampled) {
  if (ncol(sampled) < 16L || nrow(sampled) < 8192L) return(NULL)
  covariance <- stats::cov(sampled)
  if (any(!is.finite(covariance))) return(NULL)
  axes <- eigen(covariance, symmetric = TRUE)$vectors
  list(data = sampled %*% axes, axes = axes)
}

.coverage_nearest <- function(sampled, reference, search = .coverage_search_space(sampled)) {
  scale <- sqrt(ncol(reference))
  if (is.null(search)) {
    return(RANN::nn2(sampled, reference, k = 1L, eps = 0)$nn.dists[, 1L] / scale)
  }
  match <- RANN::nn2(search$data, reference %*% search$axes, k = 1L, eps = 0)$nn.idx[, 1L]
  sqrt(rowSums((sampled[match, , drop = FALSE] - reference)^2)) / scale
}

# A prior exact winner is an actual sampled configuration. Including those
# winners in the next index gives exact queries a tighter starting geometry.
.coverage_nearest_update <- function(reference, sampled, state) {
  if (!is.null(state$winners)) sampled <- rbind(sampled, state$winners)
  search <- .coverage_search_space(sampled)
  indices <- if (is.null(search)) {
    RANN::nn2(sampled, reference, k = 1L, eps = 0)$nn.idx[, 1L]
  } else {
    RANN::nn2(search$data, reference %*% search$axes, k = 1L, eps = 0)$nn.idx[, 1L]
  }
  winners <- sampled[indices, , drop = FALSE]
  best <- sqrt(rowSums((winners - reference)^2)) / sqrt(ncol(reference))
  if (!is.null(state$best)) {
    keep <- state$best < best
    winners[keep, ] <- state$winners[keep, , drop = FALSE]
    best <- pmin(best, state$best)
  }
  list(best = best, winners = winners)
}

.coverage_inside <- function(sampled, reference, search, tolerance) {
  # Allow a small guard for rotation round-off, then apply the original
  # tolerance to the distance recomputed from unrotated coordinates.
  radius <- tolerance * sqrt(ncol(reference))
  guard <- 128 * .Machine$double.eps * (1 + radius + max(abs(reference), abs(search$data)))
  match <- RANN::nn2(search$data, reference %*% search$axes, k = 1L, eps = 0,
                     searchtype = "radius", radius = radius + guard)$nn.idx[, 1L]
  found <- match > 0L
  if (any(found)) {
    original <- sampled[match[found], , drop = FALSE] - reference[found, , drop = FALSE]
    found[found] <- sqrt(rowSums(original^2)) / sqrt(ncol(reference)) <= tolerance
  }
  found
}

.coverage_binary_update <- function(reference, sampled, covered, tolerance) {
  remaining <- which(!covered)
  if (!length(remaining)) return(covered)
  search <- .coverage_search_space(sampled)
  if (is.null(search)) {
    # Use the same exact radius test when no rotation is needed.
    search <- list(data = sampled, axes = diag(ncol(sampled)))
  }
  covered[remaining] <- .coverage_inside(sampled, reference[remaining, , drop = FALSE],
                                         search, tolerance)
  covered
}

.coverage_projection <- function(reference, q) {
  fit <- stats::prcomp(reference, center = TRUE, scale. = FALSE,
                       rank. = min(q, ncol(reference)))
  list(center = fit$center, rotation = fit$rotation)
}

.coverage_project <- function(x, projection) {
  sweep(x, 2L, projection$center, "-") %*% projection$rotation
}

.coverage_binary_index <- function(reference) {
  projection <- .coverage_projection(reference, 3L)
  list(projection = projection,
       tree = coverage_reference_index_cpp(reference, .coverage_project(reference, projection)))
}

.coverage_binary_index_update <- function(index, sampled, tolerance) {
  coverage_projected_update_cpp(index$tree, sampled,
                                .coverage_project(sampled, index$projection), tolerance)
}

.coverage_sample <- function(n, k, log_total, size) {
  sampler <- coverage_sampler_cpp(n, k, log_total)
  on.exit(coverage_close_cpp(sampler))
  coverage_draw_cpp(sampler, size)
}

# This bounds one temporary matrix and nearest-neighbour index. It does not
# bound the total combination budget.
.coverage_batch_rows <- function(environment, k, distance) {
  max(1L, as.integer(4000000 / max(k, 2L * ncol(environment) + !is.null(distance))))
}

# An exact nearest-neighbour query over several batches is the minimum of
# the exact queries over each batch. Retain only the requested plot rows.
.coverage_raw_audit <- function(environment, sets, audit_space = NULL, distance = NULL,
                                geo_scale = NULL, keep_space = FALSE) {
  n <- nrow(sets)
  plot_rows <- if (keep_space) unique(round(seq(1, n, length.out = min(n, 20000L)))) else integer()
  plot_space <- if (length(plot_rows)) {
    .coverage_space(environment, sets[plot_rows, , drop = FALSE], distance, geo_scale)
  }
  nearest <- if (!is.null(audit_space)) {
    batch_rows <- .coverage_batch_rows(environment, ncol(sets), distance)
    best <- rep(Inf, nrow(audit_space))
    state <- NULL
    for (first in seq.int(1, n, by = batch_rows)) {
      rows <- seq.int(first, min(n, first + batch_rows - 1))
      sampled <- .coverage_space(environment, sets[rows, , drop = FALSE], distance, geo_scale)
      if (ncol(audit_space) >= 16L) {
        state <- .coverage_nearest_update(audit_space, sampled, state)
        best <- state$best
      } else {
        best <- pmin(best, .coverage_nearest(sampled, audit_space))
      }
    }
    best
  }
  list(nearest = nearest, space = plot_space)
}

.coverage_metrics <- function(distance, tolerance) {
  c(coverage = mean(distance <= tolerance), mean_distance = mean(distance),
    median_distance = stats::median(distance),
    q95_distance = unname(stats::quantile(distance, .95)), max_distance = max(distance))
}

.coverage_target_rows <- function(candidates, sampled, reference, reference_distance, size) {
  if (size == nrow(candidates)) return(seq_len(size))
  # Prioritise candidates closest to poorly represented reference points.
  if (is.null(sampled)) {
    closest <- rowSums(sweep(candidates, 2L, colMeans(candidates))^2)
  } else {
    closest <- .coverage_nearest(sampled, candidates)
  }
  gaps <- utils::head(order(reference_distance, decreasing = TRUE), size)
  matches <- RANN::nn2(candidates, reference[gaps, , drop = FALSE], k = 1L, eps = 0)
  first <- if (is.null(sampled)) which.max(closest) else integer()
  chosen <- unique(c(first, matches$nn.idx[, 1L]))
  utils::head(c(chosen, setdiff(order(closest, decreasing = TRUE), chosen)), size)
}

.coverage_fit_matrix <- function(design, spread_only = FALSE) {
  a <- .position_layout(design, TRUE)
  if (spread_only) a$X[, -a$pos, drop = FALSE] else a$X
}

.coverage_check_size <- function(budget, k) {
  if (any(budget > .Machine$integer.max %/% k)) {
    stop("The required budget exceeds the supported set matrix size for this order.", call. = FALSE)
  }
}

.coverage_budget_grid <- function(minimum, maximum, total, growth = 2, budgets = NULL) {
  limit <- min(maximum, total)
  if (!is.null(budgets)) {
    if (!is.numeric(budgets) || !length(budgets) ||
        any(!is.finite(budgets) | budgets < 1 | budgets != floor(budgets))) {
      stop("Supply positive integer budgets.", call. = FALSE)
    }
    return(sort(unique(pmin(budgets, limit))))
  }
  grid <- min(minimum, limit)
  while (grid[length(grid)] < limit) {
    grid <- c(grid, min(limit, ceiling(grid[length(grid)] * growth)))
  }
  grid
}

.coverage_regression <- function(environment, sets, audit, distance, tolerance, position,
                                 spread_only = FALSE, batch_cells = 2000000L) {
  if (nrow(environment) < 4L ||
      any(vapply(as.data.frame(environment), function(x) length(unique(x)) < 4L, logical(1)))) {
    return(list(reason = "Each training predictor needs at least four distinct values."))
  }
  # With three degree-two I-splines and fixed boundary knots there are no
  # interior geographic knots. The environmental basis is site-level.
  # Both are therefore identical regardless of which group initializes them.
  a <- msgdum_design(environment, sets[1L, , drop = FALSE], dist_matrix = distance,
                     dist_range = if (!is.null(distance)) .pair_distance_range(distance))
  ref <- a[c("environment_basis", "dist_basis", "dist_range")]
  matrix_for <- function(idx) {
    base <- msgdum_design(environment, idx, dist_matrix = distance, reference = ref)
    .coverage_fit_matrix(msgdum_position_design(base, environment, position), spread_only)
  }
  Y <- if (!is.null(audit)) matrix_for(audit)[, -1L, drop = FALSE]
  best <- if (!is.null(Y)) rep(Inf, nrow(Y)) else 0
  R <- NULL
  state <- NULL
  n <- nrow(sets)
  columns <- 1L + ncol(environment) *
    (3L + if (spread_only) 0L else if (position == "linear") 1L else 3L) +
    if (is.null(distance)) 0L else 3L
  batch <- max(1L, batch_cells %/% max(columns, ncol(sets)))
  for (first in seq.int(1L, n, by = batch)) {
    rows <- seq.int(first, min(n, first + batch - 1L))
    X <- matrix_for(sets[rows, , drop = FALSE])
    if (!is.null(Y)) {
      if (ncol(Y) >= 16L) {
        state <- .coverage_nearest_update(Y, X[, -1L, drop = FALSE], state)
        best <- state$best
      } else {
        best <- pmin(best, .coverage_nearest(X[, -1L, drop = FALSE], Y))
      }
    }
    # Stacked triangular factors preserve singular values without squaring
    # the condition number. Undo each QR pivot before stacking.
    decomposition <- qr(rbind(R, X), LAPACK = TRUE)
    R <- qr.R(decomposition)[, order(decomposition$pivot), drop = FALSE]
  }
  singular <- svd(R, nu = 0L, nv = 0L)$d
  rank <- sum(singular > max(n, columns) * .Machine$double.eps * singular[1L])
  condition <- if (rank == columns) singular[1L] / singular[length(singular)] else Inf
  list(rank = rank, columns = columns, condition = condition,
       audit = .coverage_metrics(best, tolerance))
}

.coverage_order <- function(scaling, k, control, distance = NULL, geo_scale = NULL,
                            strategy = "uniform", transformed = TRUE, position = "nonlinear",
                            spread_only = FALSE, keep_space = TRUE, raw_environment = NULL) {
  x <- scaling$environment
  N <- nrow(x)
  total <- round(choose(N, k))
  limit <- min(control$max_sets, total)
  exact <- total <= control$min_sets || (control$exact_pairwise && k == 2L && total <= limit)
  .coverage_check_size(if (exact) total else c(control$reference_sets, control$audit_sets), k)
  tolerance <- control$tolerance
  space <- function(sets) .coverage_space(x, sets, distance, geo_scale)
  log_total <- lchoose(N, k)
  participation <- integer(N)
  history <- list()
  # Isolate all streams up front, including the independent final audit.
  seeds <- sample.int(.Machine$integer.max, 4L)
  reference <- audit <- ref_space <- audit_space <- NULL
  sampler <- NULL
  on.exit(if (!is.null(sampler)) coverage_close_cpp(sampler))

  withr::with_seed(seeds[1L], {
    if (exact) {
      sets <- coverage_enumerate_cpp(N, k, total)
      sampled <- NULL
      metrics <- .coverage_metrics(0, tolerance)
      participation <- tabulate(sets, nbins = N)
      history <- list(.coverage_history(k, nrow(sets), metrics, participation, NA_real_))
      termination <- "complete_enumeration"
    } else {
      reference <- withr::with_seed(seeds[2L], coverage_reference_cpp(N, k, control$reference_sets))
      ref_space <- space(reference)
      rm(reference)
      sampler <- coverage_sampler_cpp(N, k, log_total)
      budget <- min(control$min_sets, limit)
      previous <- NA_real_
      termination <- "maximum_budget"
      sets <- matrix(integer(), 0L, k)
      blocks <- list()
      used <- 0L
      sampled <- NULL
      candidates <- matrix(integer(), 0L, k)
      ref_distance <- rep(Inf, nrow(ref_space))
      repeat {
        .coverage_check_size(budget, k)
        additional <- budget - used
        if (strategy == "uniform") {
          batch_rows <- .coverage_batch_rows(x, k, distance)
          for (first in seq.int(1L, additional, by = batch_rows)) {
            new <- coverage_draw_cpp(sampler, min(batch_rows, additional - first + 1L))
            participation <- participation + tabulate(new, nbins = N)
            if (budget < total) {
              ref_distance <- pmin(ref_distance, .coverage_nearest(space(new), ref_space))
            }
          }
        } else {
          # Carry unused proposals forward, without allocating the full population.
          draw <- max(0, min(total - used - nrow(candidates),
                             2 * additional + 256 - nrow(candidates),
                             .Machine$integer.max %/% k - nrow(candidates)))
          if (draw > 0) candidates <- rbind(candidates, coverage_draw_cpp(sampler, draw))
          candidate_space <- space(candidates)
          pick <- .coverage_target_rows(candidate_space, sampled, ref_space, ref_distance, additional)
          new <- candidates[pick, , drop = FALSE]
          new_space <- candidate_space[pick, , drop = FALSE]
          candidates <- candidates[-pick, , drop = FALSE]
          blocks[[length(blocks) + 1L]] <- new
          sampled <- rbind(sampled, new_space)
          participation <- participation + tabulate(new, nbins = N)
          if (budget < total) ref_distance <- pmin(ref_distance, .coverage_nearest(new_space, ref_space))
        }
        used <- budget
        if (budget >= total) ref_distance[] <- 0
        metrics <- .coverage_metrics(ref_distance, tolerance)
        improvement <- unname(metrics["coverage"] - previous)
        history[[length(history) + 1L]] <- .coverage_history(k, used, metrics, participation, improvement)
        previous <- metrics["coverage"]
        if (used >= total) {
          termination <- "complete_enumeration"
          break
        }
        if (metrics["coverage"] >= control$coverage &&
            mean(participation > 0) >= control$site_coverage) {
          termination <- "coverage_convergence"
          break
        }
        if (used >= limit) break
        budget <- min(limit, ceiling(budget * control$growth))
      }
      coverage_close_cpp(sampler)
      sampler <- NULL
      # Materialise the reproducible pilot only after stopping. The fresh
      # sample uses a distinct seed below.
      sets <- if (strategy == "uniform") withr::with_seed(
        seeds[1L], .coverage_sample(N, k, log_total, used)
      ) else do.call(rbind, blocks)
    }
  })
  exact <- nrow(sets) == total
  if (exact) {
    audit_result <- fresh_result <- .coverage_metrics(0, tolerance)
    fresh <- sets
    raw <- .coverage_raw_audit(x, sets, distance = distance, geo_scale = geo_scale,
                               keep_space = keep_space)
  } else {
    # Audit is first generated after stopping and cannot change the budget.
    audit <- withr::with_seed(seeds[3L], coverage_reference_cpp(N, k, control$audit_sets))
    audit_space <- space(audit)
    raw <- .coverage_raw_audit(x, sets, audit_space, distance, geo_scale, keep_space)
    audit_result <- .coverage_metrics(raw$nearest, tolerance)
    fresh <- withr::with_seed(seeds[4L], .coverage_sample(N, k, log_total, nrow(sets)))
    fresh_result <- .coverage_metrics(
      .coverage_raw_audit(x, fresh, audit_space, distance, geo_scale)$nearest, tolerance)
    if (termination == "coverage_convergence" && audit_result["coverage"] < control$coverage) {
      termination <- "audit_coverage_failed"
    }
  }
  rank <- if (transformed) {
    design_env <- raw_environment[, scaling$retained, drop = FALSE]
    pilot <- .coverage_regression(design_env, sets, audit, distance, tolerance, position, spread_only)
    list(pilot = pilot, fresh = if (exact) pilot else
      .coverage_regression(design_env, fresh, audit, distance, tolerance, position, spread_only))
  }
  list(sets = sets, weights = if (strategy == "uniform" || exact) rep(1, nrow(sets)) else NULL,
       fresh_sets = fresh, fresh_weights = rep(1, nrow(fresh)), order = k, n_sets = nrow(sets),
       total_combinations = total, coverage = unname(metrics["coverage"]),
       audit_coverage = unname(audit_result["coverage"]), audit = audit_result,
       fresh_audit = fresh_result, site_coverage = mean(participation > 0),
       participation = participation, fresh_participation = tabulate(fresh, nbins = N),
       history = do.call(rbind, history), exact = exact,
       converged = termination %in% c("complete_enumeration", "coverage_convergence"),
       termination = termination, regression = rank,
       space = raw$space, audit_space = if (keep_space) .coverage_thin(audit_space))
}

.coverage_history <- function(k, count, metrics, participation, improvement) {
  data.frame(order = k, n_sets = count, as.list(metrics), site_coverage = mean(participation > 0),
    min_participation = min(participation), median_participation = stats::median(participation),
    max_participation = max(participation), improvement = improvement, row.names = NULL)
}

#' Select combination budgets by environmental coverage
#'
#' Estimate how many groups represent environmental position and spread among
#' the observed sites. At each order, compare a growing sample to independent
#' uniformly drawn reference groups. Coverage is the fraction whose nearest
#' sampled group falls within a root-mean-square distance on training-site
#' standardised predictors. Position is the group mean. Spread is the mean
#' pairwise absolute difference. The same site scales are used at every order.
#'
#' @inheritParams msgdum
#' @param order One or more distinct zeta orders, at least two.
#' @param coverage Target fraction of reference groups covered (default 0.95).
#' @param tolerance Maximum RMS nearest-neighbour distance. The default 0.25
#'   is provisional and should be calibrated for the application.
#' @param site_coverage Required fraction of sites occurring in a sampled group.
#' @param min_sets,max_sets Initial group count and optional user-defined
#'   cap. The default `max_sets = Inf` allows sampling up to the number of
#'   possible groups. Small populations can be enumerated below the initial
#'   count. If a necessary allocation exceeds R's supported set-matrix size,
#'   the search reports an error. The initial count can be a
#'   vector matching `order`.
#' @param reference_sets,audit_sets Independent uniform draws with replacement
#'   for stopping and for final auditing. Their counts default to 100,000 each.
#' @param growth Factor by which the budget grows between checks.
#' @param stability Legacy stability threshold retained for compatibility.
#' @param patience Legacy argument retained for compatibility. Stability and
#'   patience do not gate stopping.
#' @param exact_pairwise Enumerate all pairs whenever they fit the maximum budget.
#' @param strategy `"uniform"` draws nested uniform samples without replacement.
#'   `"space_filling"` targets distant reference configurations from finite
#'   candidate pools as a coverage benchmark.
#' @param transformed Also evaluate audit coverage, numerical rank and condition
#'   number in the native regression basis using [msgdum_design()] and
#'   [msgdum_position_design()]. Requires at least four distinct values per
#'   retained predictor. Transformed distances omit the intercept.
#' @param repeats Number of independent uniform uncertainty repetitions.
#'   Defaults to 30. The final budget is the rounded-up mean of the selected
#'   budgets, bounded by the maximum and the number of possible groups.
#'   Use one to select the budget from a single adaptive path.
#'   Use one with `strategy = "space_filling"`.
#' @param interval Central empirical interval across repetitions (default 0.95).
#' @param uncertainty_budgets Optional positive integer reporting counts. By
#'   default use common checkpoints through the latest stopping budget and up
#'   to two additional checkpoints, including the exact pairwise endpoint
#'   where feasible. Custom reporting counts leave the adaptive
#'   stopping checkpoints unchanged.
#' @param cores Number of parallel worker processes for the uncertainty
#'   repetitions. Defaults to two. Use one for serial execution or when
#'   memory is limited. Seeded results agree across worker counts.
#' @param spread_only Omit position columns from transformed diagnostics for a
#'   spread-only design. Raw-space coverage still considers position and spread.
#' @param community Optional sites-by-taxa matrix of nonnegative abundances.
#'   With a community, assess joint response and predictor representation,
#'   using `"uniform"`, `"species"` and/or `"environmental"` strategies
#'   (default all three).
#' @param type Response for the community-aware diagnostic, either
#'   `"abundance"` (default) or `"incidence"`.
#' @param response_coverage,joint_coverage Community-aware geometric coverage
#'   targets for dissimilarity and for the combined configuration space.
#'   Both default to `coverage`.
#' @param distribution_tolerance Maximum empirical CDF distance for each
#'   marginal and projected distribution in the community-aware diagnostic.
#' @param strata Fixed stratum labels for environmental sampling. By default
#'   this sampler uses quartiles of the first environmental predictor.
#' @returns With a community, a `multisite_joint_sampling` object with
#'   `summary`, `history`, `repetitions`, `audit`,
#'   `reference_diagnostics` and `settings`. Summary metrics come from the
#'   independent audit when available, or the last common pilot checkpoint.
#'   Use `plot(x, type = "budget")` for estimated budgets and intervals.
#'
#'   With environmental data alone, a `multisite_sampling` object. Its `results` list has one entry per
#'   order with the stopped sample (`sets`), independent same-size uniform
#'   sample (`fresh_sets`), audit coverage for both, site participation,
#'   stopping history, termination status and regression diagnostics. With
#'   repetitions, both set fields refer to the final uniform sample and
#'   `audit_passed` records whether its independent coverage reached the target.
#'   Use `fresh_sets` and `fresh_weights` for uniform fixed-size estimation
#'   conditional on the selected budget. Targeted samples carry no regression
#'   weights unless enumerated. The object also contains training-site scaling.
#'   With repeated sampling, `uncertainty` contains repetition-level audit
#'   `history`, grouped summaries in `summary`, replicate stopping outcomes in
#'   `selection`, and budget and termination summaries in `selection_summary`.
#' @section Community-aware diagnostic:
#' The dissimilarity response is the same as in additive MS-GDUM. It is
#' one minus shared relative abundance or shared richness divided by mean
#' richness. Environmental position, environmental spread, geographic spread,
#' and response are standardised from a common uniform reference. Constant
#' reference columns are excluded from distances. The environmental block
#' uses RMS distance, and the joint distance is the RMS of environmental
#' and response distances, with an inactive block omitted. This describes
#' ecological configurations before fitting.
#'
#' Geometric coverage uses observed configurations without weights. Marginal
#' and fixed projected CDF discrepancies use the analysis weights, including
#' species-informed importance weights. Environmental sampling uses the same
#' uncorrected unit weights as the fitting workflow, so its agreement is
#' assessed empirically. The projections approximate joint distributional
#' agreement. Effective sample size describes weight concentration among
#' groups of the observed sites.
#'
#' A path stops when all coverage, distribution and site targets pass.
#' At least 90 percent of paths must pass before their rounded-up mean budget
#' is recommended. A fresh draw is then evaluated against the common
#' independent audit. A reference/audit discrepancy above tolerance is reported
#' as insufficient reference precision before any pilot is run. Constant
#' response is reported even when representation criteria pass.
#'
#' If the full population fits the requested reference count, it replaces both
#' empirical references. Otherwise each reference uses independent uniform
#' draws. When enumeration fits a supported index matrix and costs no more
#' than the next checkpoint, the diagnostic offers it as a common alternative.
#' Environmental paths can also flag persistent distribution discrepancy after
#' three consecutive checkpoints with sufficient geometric support and CDF
#' changes no larger than half the excess discrepancy. This is a practical
#' stopping rule for an unweighted design.
#'
#' The controls `stability`, `patience`, `exact_pairwise`, `transformed`,
#' `position`, `spread_only`, and `uncertainty_budgets` apply only to the
#' environmental-only diagnostic.
#' @section Assumptions and limitations:
#' Coverage describes the observed environmental space. An independent audit
#' can fail after reference-based convergence. It never changes the chosen
#' budget. Adaptive stopping need not preserve equal inclusion probabilities.
#' Each adaptive path stops when reference coverage and site participation
#' meet their targets, subject to the budget and enumeration settings.
#' Coverage describes environmental representation. Use [msgdum_budget()]
#' to diagnose numerical precision of fitted effects.
#' Empirical intervals describe combination-sampling variability conditional on
#' a common independent audit. The Monte Carlo standard error (`mcse`) describes
#' precision of the estimated mean across repetitions. The history fields
#' `audit_mcse`, `audit_lower` and `audit_upper` separately describe finite-audit
#' uncertainty for each fixed sample using binomial Wilson limits. Exact
#' enumeration has known coverage and needs no audit. Selected-budget quantiles
#' include capped runs and describe realised computational budgets.
#' Uniform pilots retain the sampler state and per-reference diagnostics between
#' batches. With sufficiently many environmental dimensions, projected searches
#' find candidate neighbours and verify them in the original standardised
#' space. Exact nearest distances and transformed regression diagnostics are
#' evaluated in batches. The final fixed-size samples still occupy memory.
#' A compact rank sampler can produce different seeded draws from older
#' versions for some combination populations, with the same uniform
#' distribution without replacement.
#' Constant predictors are omitted. When `transformed = FALSE` and every
#' predictor is constant, environmental distances are zero. Geographic spread,
#' when requested, uses the training pair-distance mean and standard deviation.
#' @examples
#' x <- data.frame(pH = seq(5, 8, length.out = 15))
#' design <- msgdum_sampling(x, order = c(2, 3), min_sets = 30,
#'                           max_sets = 200, reference_sets = 100, repeats = 1, seed = 12)
#' summary(design)
#' plot(design)
#' @export
msgdum_sampling <- function(environment, order = 2L, coverage = .95, tolerance = .25,
    site_coverage = 1, min_sets = 3000L, max_sets = Inf,
    reference_sets = 100000L, growth = 2, stability = .005, patience = 2L,
    exact_pairwise = TRUE, seed = NULL, coordinates = NULL, lonlat = FALSE,
    geographic = FALSE, strategy = c("uniform", "space_filling"),
    transformed = TRUE, position = c("linear", "nonlinear"), spread_only = FALSE,
    audit_sets = reference_sets, repeats = 30L, interval = .95,
    uncertainty_budgets = NULL, cores = 2L, community = NULL,
    type = c("abundance", "incidence"), response_coverage = coverage,
    joint_coverage = coverage, distribution_tolerance = .10, strata = NULL) {
  repeats <- .set_design_integer(repeats, "repeats", maximum = (.Machine$integer.max - 1L) %/% 2L)
  cores <- .set_design_integer(cores, "cores")
  if (!is.numeric(interval) || length(interval) != 1L || !is.finite(interval) ||
      interval <= 0 || interval >= 1) {
    stop("`interval` must be in (0, 1).", call. = FALSE)
  }
  if (!is.null(community)) {
    if (!length(min_sets) || !length(min_sets) %in% c(1L, length(order))) {
      stop("Supply one min_sets value or one per order.", call. = FALSE)
    }
    starts <- vapply(rep_len(min_sets, length(order)), .set_design_integer, integer(1L),
                     name = "min_sets")
    controls <- .coverage_controls(coverage, tolerance, site_coverage, max(starts),
      max_sets, reference_sets, growth, audit_sets = audit_sets)
    controls$min_sets <- starts
    controls$repeats <- repeats
    controls$cores <- cores
    controls$interval <- interval
    controls$response_coverage <- .coverage_fraction(response_coverage, "response_coverage")
    controls$joint_coverage <- .coverage_fraction(joint_coverage, "joint_coverage")
    controls$distribution_tolerance <- .coverage_fraction(distribution_tolerance, "distribution_tolerance")
    strategies <- c("uniform", "species", "environmental")
    if (!missing(strategy)) strategies <- match.arg(strategy, strategies, several.ok = TRUE)
    return(.msgdum_joint_sampling(community, environment, order, match.arg(type), coordinates,
                                   lonlat, geographic, unique(strategies), strata, controls, seed))
  }
  scaling <- .coverage_scaling(environment, allow_constant = !transformed)
  n <- nrow(scaling$environment)
  if (!length(order) || anyDuplicated(order)) stop("Supply distinct orders.", call. = FALSE)
  orders <- vapply(order, .zeta_order_integer, integer(1L), n = n, minimum = 2L)
  if (!length(min_sets) || !length(min_sets) %in% c(1L, length(orders))) {
    stop("Supply one min_sets value or one per order.", call. = FALSE)
  }
  strategy <- match.arg(strategy)
  if (repeats > 1L && strategy != "uniform") {
    stop("Repeated uncertainty requires strategy = 'uniform'. Use repeats = 1 for space filling.",
         call. = FALSE)
  }
  if (!is.null(uncertainty_budgets)) {
    .coverage_budget_grid(1, 1, 1, budgets = uncertainty_budgets)
  }
  position <- match.arg(position)
  .coverage_flag(transformed, "transformed")
  .coverage_flag(spread_only, "spread_only")
  .coverage_flag(geographic, "geographic")
  .coverage_flag(lonlat, "lonlat")
  xy <- .msgdum_coordinates(coordinates, n, lonlat)
  if (geographic && is.null(xy)) stop("Supply coordinates for geographic spread.", call. = FALSE)
  distance <- if (geographic) site_distances(xy, lonlat)
  geo_scale <- if (geographic) {
    pairs <- stats::as.dist(distance)
    spread <- stats::sd(pairs)
    c(mean(pairs), if (is.finite(spread) && spread > 0) spread else 1)
  }
  minimum <- rep_len(min_sets, length(orders))
  controls <- lapply(minimum, function(m) .coverage_controls(
    coverage, tolerance, site_coverage, m, max_sets, reference_sets, growth, stability,
    patience, exact_pairwise, audit_sets))
  raw <- as.matrix(environment)
  colnames(raw) <- names(scaling$retained)
  draw <- function() {
    uncertainty <- if (repeats > 1L) .coverage_uncertainty(
      scaling, orders, controls, repeats, interval, uncertainty_budgets, distance, geo_scale, cores)
    results <- Map(function(k, control) {
      if (is.null(uncertainty)) {
        return(.coverage_order(scaling, k, control, distance, geo_scale, strategy,
          transformed, position, spread_only, raw_environment = raw))
      }
      .coverage_final_sample(scaling, k, control,
        uncertainty$selection[uncertainty$selection$order == k, , drop = FALSE],
        .coverage_mean_history(uncertainty$history, k), distance, geo_scale,
        transformed, position, spread_only, raw_environment = raw)
    }, orders, controls)
    names(results) <- as.character(orders)
    out <- list(results = results, orders = orders, strategy = strategy, target = coverage,
      tolerance = tolerance, site_target = site_coverage, environmental_scaling = scaling,
      geographic_scaling = geo_scale, controls = controls, seed = seed, uncertainty = uncertainty)
    structure(out, class = "multisite_sampling")
  }
  if (is.null(seed)) draw() else withr::with_seed(seed, draw())
}

#' Representation of observed environmental space across site counts
#'
#' Draw nested random subsets of the observed sites in each repetition and
#' measure how much of their standardised environmental space they represent.
#' This diagnostic describes the observed sites and does not estimate
#' statistical power or sample size for unsampled environments.
#' @inheritParams msgdum_sampling
#' @param sizes Site counts to test. By default uses up to 15 logarithmically
#'   spaced counts between 10 (or the number of sites, if smaller) and all sites.
#' @param repeats Number of independent site permutations.
#' @returns A data frame of coverage and the 95th percentile and maximum
#'   nearest-site distance per site count and repetition.
#' @examples
#' site_coverage_curve(data.frame(pH = 1:15), sizes = c(5, 15), repeats = 2, seed = 8)
#' @export
site_coverage_curve <- function(environment, sizes = NULL, tolerance = .25,
                                repeats = 20L, seed = NULL) {
  x <- .coverage_scaling(environment)$environment
  n <- nrow(x)
  repeats <- .set_design_integer(repeats, "repeats")
  .coverage_scalar(tolerance, "tolerance", 0)
  if (is.null(sizes)) sizes <- round(exp(seq(log(min(10L, n)), log(n), length.out = 15L)))
  if (!is.numeric(sizes) || !length(sizes) || any(!is.finite(sizes) | sizes != floor(sizes))) {
    stop("Supply whole site counts.", call. = FALSE)
  }
  sizes <- sort(unique(pmin(n, pmax(1L, sizes))))
  draw <- function() do.call(rbind, lapply(seq_len(repeats), function(r) {
    sites <- sample.int(n)
    do.call(rbind, lapply(sizes, function(m) {
      diagnostics <- .coverage_metrics(
        .coverage_nearest(x[sites[seq_len(m)], , drop = FALSE], x), tolerance)
      data.frame(replicate = r, n_sites = m, as.list(diagnostics[
        c("coverage", "q95_distance", "max_distance")]), row.names = NULL)
    }))
  }))
  if (is.null(seed)) draw() else withr::with_seed(seed, draw())
}
