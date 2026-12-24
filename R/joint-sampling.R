.joint_scaler <- function(x) {
  center <- colMeans(x)
  scale <- apply(x, 2L, stats::sd)
  list(center = center, scale = scale, keep = is.finite(scale) & scale > 1e-10,
       columns = colnames(x))
}

.joint_standardise <- function(x, scaler) {
  keep <- scaler$keep
  z <- sweep(x[, keep, drop = FALSE], 2L, scaler$center[keep], "-")
  sweep(z, 2L, scaler$scale[keep], "/")
}

.joint_embedding <- function(environment, response) {
  active <- (ncol(environment) > 0L) + (ncol(response) > 0L)
  if (!active) return(matrix(0, nrow(environment), 1L))
  cbind(environment / sqrt(active * max(1L, ncol(environment))),
        response / sqrt(active * max(1L, ncol(response))))
}

.joint_directions <- function(n_environment, n_random = 32L, seed = 123L,
                              response_active = TRUE) {
  d <- n_environment + as.integer(response_active)
  if (!d) return(matrix(numeric(), 1L, 0L))
  main <- diag(d)
  if (response_active && n_environment) {
    sums <- differences <- main[, seq_len(n_environment), drop = FALSE]
    sums[d, ] <- 1
    differences[d, ] <- -1
    main <- cbind(main, sums / sqrt(2), differences / sqrt(2))
  }
  random <- withr::with_seed(seed, matrix(stats::rnorm(d * n_random), d))
  cbind(main, sweep(random, 2L, sqrt(colSums(random^2)), "/"))
}

.joint_raw <- function(idx, inputs) {
  space <- .coverage_space(inputs$environment, idx, inputs$distance, c(0, 1))
  response <- .gdum_group_response(inputs$community, idx, inputs$component)
  # The model accepts only occupied sites. Still use its response validity mask.
  list(raw = cbind(space[response$keep, , drop = FALSE], dissimilarity = response$y[response$keep]),
       keep = response$keep,
       shared = shared_species_cpp(inputs$presence, idx[response$keep, , drop = FALSE]) > 0L)
}

.joint_scales <- function(raw, p) {
  blocks <- list(position = seq.int(1L, 2L*p, 2L), spread = seq.int(2L, 2L*p, 2L),
                 response = ncol(raw))
  if (ncol(raw) > 2L*p + 1L) blocks$geography <- 2L*p + 1L
  lapply(blocks, function(j) list(columns = j, scale = .joint_scaler(raw[, j, drop = FALSE])))
}

.joint_config <- function(raw, scales) {
  z <- lapply(scales, function(s) .joint_standardise(raw[, s$columns, drop = FALSE], s$scale))
  environment <- do.call(cbind, z[setdiff(names(z), "response")])
  joint <- .joint_embedding(environment, z$response)
  zero <- matrix(0, nrow(raw), 1L)
  list(environmental = if (ncol(environment)) environment else zero,
       response = if (ncol(z$response)) z$response else zero, joint = joint,
       active = c(environment = ncol(environment), response = ncol(z$response)))
}

.joint_coverage_reference <- function(sampled, reference, tolerance = .25, rms = TRUE) {
  sampled <- as.matrix(sampled)
  reference <- as.matrix(reference)
  stopifnot(ncol(sampled) == ncol(reference))
  if (!nrow(sampled)) return(0)
  mean(.coverage_nearest(sampled, reference) <=
         if (rms) tolerance else tolerance / sqrt(ncol(sampled)))
}

.joint_weighted_cdf <- function(x, w, grid) {
  stopifnot(length(x) == length(w), all(is.finite(x)), all(is.finite(w)),
            all(w >= 0), sum(w) > 0)
  i <- order(x)
  c(0, cumsum(w[i]) / sum(w))[findInterval(grid, x[i]) + 1L]
}

.joint_cdf_distance <- function(x, weights, reference) {
  grid <- sort(unique(c(x, reference)))
  max(abs(.joint_weighted_cdf(x, weights, grid) -
            .joint_weighted_cdf(reference, rep(1, length(reference)), grid)))
}

.joint_projected_distance <- function(sampled, weights, reference, directions) {
  distances <- vapply(seq_len(ncol(directions)), function(j) {
    .joint_cdf_distance(drop(sampled %*% directions[, j]), weights,
                        drop(reference %*% directions[, j]))
  }, numeric(1L))
  c(maximum = max(distances), median = stats::median(distances))
}

.joint_ess <- function(w) {
  stopifnot(all(is.finite(w)), all(w >= 0), sum(w) > 0)
  sum(w)^2 / sum(w^2)
}

# Checking both sides of each reference jump gives the exact sup norm:
# between jumps the reference is flat and the candidate CDF is monotone.
.joint_cdf_target <- function(x) {
  grid <- sort(unique(x))
  n <- tabulate(match(x, grid), length(grid))
  list(grid = grid, before = (cumsum(n) - n) / length(x),
       through = cumsum(n) / length(x))
}

.joint_cdf_add <- function(x, w, target, counts) {
  add <- function(count, bins) {
    sums <- rowsum(w, bins, reorder = FALSE)
    j <- as.integer(rownames(sums))
    count[j] <- count[j] + drop(sums)
    count
  }
  list(before = add(counts$before, findInterval(x, target$grid) + 1L),
       through = add(counts$through, findInterval(x, target$grid, left.open = TRUE) + 1L))
}

.joint_target <- function(raw, scales, directions) {
  config <- .joint_config(raw, scales)
  values <- cbind(raw, config$joint %*% directions)
  list(config = config, cdf = lapply(seq_len(ncol(values)), function(j) .joint_cdf_target(values[, j])),
       marginal = seq_len(ncol(raw)), projected = ncol(raw) + seq_len(ncol(directions)))
}

.joint_state <- function(target) {
  list(hit = lapply(target$config[1:3], function(z) rep(FALSE, nrow(z))),
       counts = lapply(target$cdf, function(z) {
         v <- numeric(length(z$grid) + 1L)
         list(before = v, through = v)
       }),
       weight = 0, weight_squared = 0, shared = 0, weighted_shared = 0)
}

.joint_update <- function(state, batch, weights, target, scales, directions, tolerance,
                          indices = NULL) {
  if (!length(weights)) return(state)
  config <- .joint_config(batch$raw, scales)
  for (metric in names(state$hit)) {
    cutoff <- if (metric == "joint") tolerance / sqrt(ncol(config$joint)) else tolerance
    state$hit[[metric]] <- if (is.null(indices)) {
      .coverage_binary_update(target$config[[metric]], config[[metric]], state$hit[[metric]], cutoff)
    } else {
      .coverage_binary_index_update(indices[[metric]], config[[metric]], cutoff)
    }
  }
  values <- cbind(batch$raw, config$joint %*% directions)
  state$counts <- lapply(seq_along(target$cdf), function(j) {
    .joint_cdf_add(values[, j], weights, target$cdf[[j]], state$counts[[j]])
  })
  state$weight <- state$weight + sum(weights)
  state$weight_squared <- state$weight_squared + sum(weights^2)
  state$shared <- state$shared + sum(batch$shared)
  state$weighted_shared <- state$weighted_shared + sum(weights[batch$shared])
  state
}

.joint_metrics <- function(state, target, draws, valid, participation, unique_sets) {
  if (!state$weight) stop("No groups have a defined response and positive weight.")
  cdf <- lapply(seq_along(target$cdf), function(j) {
    lapply(state$counts[[j]], function(z) cumsum(utils::head(z, -1L)) / state$weight)
  })
  delta <- vapply(seq_along(cdf), function(j) {
    max(abs(cdf[[j]]$before - target$cdf[[j]]$before),
        abs(cdf[[j]]$through - target$cdf[[j]]$through))
  }, numeric(1L))
  projected <- delta[target$projected]
  ess <- state$weight^2 / state$weight_squared
  list(row = data.frame(
    environmental_coverage = mean(state$hit$environmental),
    response_coverage = mean(state$hit$response), joint_coverage = mean(state$hit$joint),
    marginal_distance = max(delta[target$marginal]),
    median_marginal_distance = stats::median(delta[target$marginal]),
    projected_distance = if (length(projected)) max(projected) else 0,
    median_projected_distance = if (length(projected)) stats::median(projected) else 0,
    draws = draws, valid_draws = valid, unique_combinations = unique_sets,
    site_coverage = mean(participation), shared_fraction = state$shared / valid,
    weighted_shared_fraction = state$weighted_shared / state$weight,
    effective_sample_size = ess, ess_fraction = ess / draws
  ), cdf = unlist(cdf, use.names = FALSE))
}

.joint_pass <- function(metrics, settings) {
  with(metrics, environmental_coverage >= settings$coverage &
         response_coverage >= settings$response_coverage &
         joint_coverage >= settings$joint_coverage &
         marginal_distance <= settings$distribution_tolerance &
         projected_distance <= settings$distribution_tolerance &
         site_coverage >= settings$site_coverage)
}

.joint_sample <- function(inputs, order, strategy, m) {
  sampling <- if (strategy == "uniform") "random" else strategy
  .msgdum_sets(inputs$community, order, sampling, m, inputs$strata)
}

.joint_run <- function(seed, inputs, order, strategy, settings, space, target, exact = NULL,
                       fixed = NULL) {
  withr::with_seed(seed, {
    state <- .joint_state(target)
    draws <- valid <- 0
    visited <- rep(FALSE, nrow(inputs$community))
    keys <- character()
    pending <- NULL
    history <- list()
    previous <- NULL
    persistent <- 0L
    stop_at <- if (is.null(fixed)) settings$min_sets else fixed
    batch_rows <- max(1L, min(20000L, 1000000L %/% max(order, length(target$cdf))))
    cycle <- if (strategy == "environmental") max(1L, length(visited) %/% order) else 1L

    repeat {
      if (stop_at >= 2^53) {
        termination <- "integer_precision_limit"
        break
      }
      while (draws < stop_at) {
        add <- min(batch_rows, stop_at - draws)
        if (!is.null(exact)) {
          sample <- list(idx = exact[seq.int(draws + 1, length.out = add), , drop = FALSE],
                         weights = rep(1, add))
        } else {
          # The environmental sampler's permutations reset on complete
          # cycles. Carry a partial cycle across checkpoint boundaries.
          waiting <- if (is.null(pending)) 0L else nrow(pending$idx)
          if (waiting < add) {
            needed <- ceiling((add - waiting) / cycle) * cycle
            more <- .joint_sample(inputs, order, strategy, needed)
            pending <- list(idx = rbind(pending$idx, more$idx),
                            weights = c(pending$weights, more$weights))
          }
          take <- seq_len(add)
          sample <- list(idx = pending$idx[take, , drop = FALSE], weights = pending$weights[take])
          pending <- list(idx = pending$idx[-take, , drop = FALSE], weights = pending$weights[-take])
        }
        batch <- .joint_raw(sample$idx, inputs)
        count <- sum(batch$keep)
        if (count) visited[as.vector(sample$idx[batch$keep, , drop = FALSE])] <- TRUE
        valid <- valid + count
        draws <- draws + add
        if (!is.null(keys) && draws <= min(100000L, 1000000L %/% order) && is.null(exact)) {
          batch_keys <- apply(sample$idx, 1L, function(z) paste(sort.int(z), collapse = ","))
          keys <- unique(c(keys, batch_keys))
        } else keys <- NULL
        state <- .joint_update(state, batch, sample$weights[batch$keep],
                               target, space$scales, space$directions, settings$tolerance)
      }
      metrics <- .joint_metrics(state, target, draws, valid, visited,
                                if (!is.null(exact)) draws else if (is.null(keys)) NA_real_ else length(keys))
      history[[length(history) + 1L]] <- cbind(budget = draws, metrics$row)
      if (!is.null(fixed) || .joint_pass(metrics$row, settings)) {
        termination <- if (.joint_pass(metrics$row, settings)) "passed" else "audit_failed"
        break
      }
      if (draws >= settings$max_sets) {
        termination <- "maximum_budget"
        break
      }
      if (strategy == "environmental") {
        d <- metrics$row
        excess <- max(d$marginal_distance, d$projected_distance) - settings$distribution_tolerance
        support <- d$environmental_coverage >= settings$coverage &&
          d$response_coverage >= settings$response_coverage && d$joint_coverage >= settings$joint_coverage &&
          d$site_coverage >= settings$site_coverage
        steady <- support && excess > 0 && !is.null(previous) &&
          max(abs(metrics$cdf - previous)) <= excess / 2
        persistent <- if (steady) persistent + 1L else 0L
        previous <- metrics$cdf
        if (persistent >= 3L) {
          termination <- "persistent_distribution_mismatch"
          break
        }
      }
      stop_at <- min(settings$max_sets, ceiling(draws * settings$growth))
      if (settings$possible <= stop_at && settings$possible <= .Machine$integer.max %/% order &&
          settings$possible <= settings$max_sets) {
        termination <- "exact_alternative"
        break
      }
    }
    list(history = do.call(rbind, history), termination = termination)
  })
}

.joint_reference <- function(inputs, order, settings, seeds) {
  total <- settings$possible
  n <- nrow(inputs$community)
  exact <- total <= settings$reference_sets && total <= .Machine$integer.max %/% order
  get_groups <- function(m, seed) {
    .coverage_check_size(m, order)
    withr::with_seed(seed, coverage_reference_cpp(n, order, m))
  }
  idx <- if (exact) coverage_enumerate_cpp(n, order, total) else
    get_groups(settings$reference_sets, seeds[1L])
  reference <- .joint_raw(idx, inputs)
  audit <- if (exact) reference else .joint_raw(get_groups(settings$audit_sets, seeds[2L]), inputs)
  scales <- .joint_scales(reference$raw, ncol(inputs$environment))
  active <- .joint_config(reference$raw, scales)$active
  directions <- .joint_directions(active[["environment"]], seed = seeds[3L],
                                  response_active = active[["response"]] > 0)
  target <- .joint_target(reference$raw, scales, directions)
  check <- .joint_update(.joint_state(target), audit, rep(1, nrow(audit$raw)), target,
                         scales, directions, settings$tolerance)
  baseline <- .joint_metrics(check, target, nrow(audit$raw), nrow(audit$raw), rep(TRUE, n),
                             NA_real_)$row
  constants <- unlist(lapply(scales, function(z) z$scale$columns[!z$scale$keep]), use.names = FALSE)
  diagnostics <- data.frame(
    order = order, reference_sets = nrow(reference$raw), audit_sets = nrow(audit$raw), exact = exact,
    marginal_distance = baseline$marginal_distance, projected_distance = baseline$projected_distance,
    reference_shared_fraction = mean(reference$shared), audit_shared_fraction = mean(audit$shared),
    constant_response = active[["response"]] == 0L, constant_environment = active[["environment"]] == 0L,
    constant_dimensions = paste(constants, collapse = ", "), directions = ncol(directions),
    sufficient_precision = max(baseline$marginal_distance, baseline$projected_distance) <=
      settings$distribution_tolerance
  )
  list(scales = scales, directions = directions, target = target,
       audit = .joint_target(audit$raw, scales, directions), diagnostics = diagnostics)
}

.joint_worker <- function(r, seeds, inputs, order, strategy, settings, space) {
  tryCatch(.joint_run(seeds[r], inputs, order, strategy, settings, space, space$target),
           error = function(e) list(history = NULL, termination = "computational_error",
                                    detail = conditionMessage(e)))
}

.joint_order <- function(inputs, order, strategies, settings, seeds, cluster) {
  n <- nrow(inputs$community)
  total <- round(choose(n, order))
  settings$possible <- total
  reference_time <- system.time(space <- .joint_reference(inputs, order, settings, seeds$reference))
  enough_reference <- space$diagnostics$sufficient_precision
  exact_available <- total <= settings$max_sets && total <= .Machine$integer.max %/% order
  prefer_exact <- exact_available && total <= settings$min_sets
  sample_runs <- if (is.null(cluster)) lapply else function(...) {
    parallel::parLapplyLB(cluster, ..., chunk.size = 1L)
  }
  metric_names <- c("environmental_coverage", "response_coverage", "joint_coverage",
    "marginal_distance", "median_marginal_distance", "projected_distance",
    "median_projected_distance", "draws", "valid_draws", "unique_combinations",
    "site_coverage", "shared_fraction", "weighted_shared_fraction",
    "effective_sample_size", "ess_fraction")
  blank <- as.data.frame(stats::setNames(as.list(rep(NA_real_, length(metric_names))), metric_names))
  # Retain typed columns for orders where the precision preflight fails.
  blank_history <- cbind(order = order, strategy = "", replicate = 0L, budget = 0, blank)[FALSE, ]
  blank_audit <- cbind(order = order, strategy = "", budget = 0, audit_passed = FALSE, blank)[FALSE, ]

  summarise_strategy <- function(strategy, estimate, selected, status, audit, metrics,
                                 weighting, seconds, source) {
    available <- selected[is.finite(selected)]
    bounds <- if (length(available)) stats::quantile(available, c(.025, .975), names = FALSE) else
      c(NA_real_, NA_real_)
    cbind(data.frame(
      order = order, strategy = strategy, possible = total, recommended_sets = estimate,
      median_sets = if (length(available)) stats::median(available) else NA_real_,
      mean_sets = if (length(available)) mean(available) else NA_real_,
      sd_sets = stats::sd(available), lower_sets = bounds[1L], upper_sets = bounds[2L],
      passing_fraction = if (length(selected)) mean(is.finite(selected)) else NA_real_,
      audit_passed = if (nrow(audit)) audit$audit_passed else NA,
      weighting_status = weighting, termination = status, runtime_seconds = seconds,
      metrics_source = source, stringsAsFactors = FALSE
    ), metrics)
  }
  results <- lapply(strategies, function(strategy) {
    started <- proc.time()[["elapsed"]]
    detail <- if (!enough_reference) "insufficient_reference_precision" else
      if (prefer_exact) "exact_alternative"
    paths <- if (is.null(detail)) {
      sample_runs(seq_len(settings$repeats), .joint_worker,
                  seeds = seeds$pilot[[strategy]], inputs = inputs, order = order,
                  strategy = strategy, settings = settings, space = space)
    } else rep(list(list(history = NULL, termination = detail)), settings$repeats)
    rows <- lapply(seq_along(paths), function(i) {
      run <- paths[[i]]
      if (!is.null(run$history)) {
        cbind(order = order, strategy = strategy, replicate = i, run$history)
      }
    })
    history <- do.call(rbind, c(list(blank_history), rows))
    reps <- do.call(rbind, lapply(seq_along(paths), function(i) {
      run <- paths[[i]]
      last <- if (is.null(run$history)) NA_real_ else utils::tail(run$history$budget, 1L)
      data.frame(order = order, strategy = strategy, replicate = i,
                 passing_sets = if (run$termination == "passed") last else NA_real_,
                 last_budget = last, termination = run$termination,
                 detail = if (is.null(run$detail)) NA_character_ else run$detail)
    }))
    passed <- mean(is.finite(reps$passing_sets))
    estimate <- if (passed >= .90) ceiling(mean(reps$passing_sets, na.rm = TRUE)) else NA_real_
    audit <- blank_audit
    audit_error <- NULL
    if (is.finite(estimate)) {
      checked <- tryCatch(.joint_run(seeds$final[[strategy]], inputs, order, strategy, settings,
                                     space, space$audit, fixed = estimate),
                          error = function(e) list(history = NULL, detail = conditionMessage(e)))
      if (!is.null(checked$history)) {
        audit <- cbind(order = order, strategy = strategy,
                       audit_passed = checked$termination == "passed", checked$history)
      } else {
        audit_error <- checked$detail
      }
    }
    status <- if (nrow(audit)) {
      if (audit$audit_passed) "verified" else "audit_failed"
    } else if (!is.null(audit_error)) {
      "audit_computational_error"
    } else if (!is.null(detail)) {
      detail
    } else if (passed > 0) {
      "insufficient_passing_repetitions"
    } else if (length(unique(reps$termination)) == 1L) {
      reps$termination[1L]
    } else "no_representative_budget"

    source <- "unavailable"
    metrics <- blank
    if (nrow(history)) {
      support <- table(history$budget)
      common <- as.numeric(names(support)[support == settings$repeats])
      if (length(common)) {
        metrics <- as.data.frame(lapply(history[history$budget == max(common), names(blank)], mean))
        source <- "last_common_pilot_checkpoint"
      }
    }
    if (nrow(audit)) {
      metrics <- audit[, names(blank), drop = FALSE]
      source <- "independent_audit"
    }
    weighting <- switch(strategy, uniform = "uniform_unit_weights",
      species = "uniform_target_importance_weights",
      environmental = "environmental_unit_weights_uncorrected")
    summary <- summarise_strategy(strategy, estimate, reps$passing_sets, status, audit, metrics,
                                  weighting, proc.time()[["elapsed"]] - started, source)
    summary$audit_detail <- if (is.null(audit_error)) NA_character_ else audit_error
    list(summary = summary, history = history, repetitions = reps, audit = audit)
  })

  offer_exact <- enough_reference && exact_available &&
    any(vapply(results, function(z) any(z$repetitions$termination == "exact_alternative"), logical(1L)))
  if (offer_exact) {
    started <- proc.time()[["elapsed"]]
    audited <- tryCatch({
      all_sets <- coverage_enumerate_cpp(n, order, total)
      .joint_run(seeds$exact, inputs, order, "exact", settings, space, space$audit,
                 exact = all_sets, fixed = total)
    }, error = function(e) list(history = NULL, detail = conditionMessage(e)))
    audit <- if (!is.null(audited$history)) {
      cbind(order = order, strategy = "exact", audit_passed = audited$termination == "passed",
            audited$history)
    } else blank_audit
    status <- if (!nrow(audit)) "audit_computational_error" else
      if (audit$audit_passed) "verified_exact" else "audit_failed"
    exact_summary <- summarise_strategy(
      "exact", total, numeric(), status, audit, if (nrow(audit)) audit[, names(blank)] else blank,
      "exact_population", proc.time()[["elapsed"]] - started,
      if (nrow(audit)) "independent_audit" else "unavailable")
    exact_summary$audit_detail <- if (is.null(audited$detail)) NA_character_ else audited$detail
    results[[length(results) + 1L]] <- list(summary = exact_summary, history = blank_history,
      repetitions = results[[1L]]$repetitions[FALSE, ], audit = audit)
  }
  combined <- lapply(c("summary", "history", "repetitions", "audit"), function(field) {
    out <- do.call(rbind, lapply(results, "[[", field))
    rownames(out) <- NULL
    out
  })
  names(combined) <- c("summary", "history", "repetitions", "audit")
  s <- combined$summary
  verified <- which(s$audit_passed %in% TRUE)
  s$best_verified <- FALSE
  if (length(verified)) {
    s$best_verified[verified] <- s$recommended_sets[verified] == min(s$recommended_sets[verified])
  }
  combined$summary <- s
  space$diagnostics$runtime_seconds <- reference_time[["elapsed"]]
  combined$reference_diagnostics <- space$diagnostics
  combined
}

.msgdum_joint_sampling <- function(community, environment, order, type, coordinates, lonlat,
                                  geographic, strategy, strata, control, seed) {
  .coverage_flag(lonlat, "lonlat")
  .coverage_flag(geographic, "geographic")
  if (!length(order) || anyDuplicated(order)) stop("Supply distinct orders.", call. = FALSE)
  x <- .msgdum_input(community, environment, coordinates, lonlat, geographic,
                     order[1L], "random", 1L, strata, .001)
  n <- nrow(x$community)
  orders <- vapply(order, .zeta_order_integer, integer(1L), n = n, minimum = 2L)
  if (is.null(strata) && "environmental" %in% strategy) {
    first <- x$environment[[1L]]
    breaks <- unique(stats::quantile(first, seq(0, 1, .25), names = FALSE))
    strata <- if (length(breaks) > 1L) cut(first, breaks, include.lowest = TRUE) else rep(1L, n)
  }
  inputs <- list(community = x$community, environment = as.matrix(x$environment),
                 presence = (x$community > 0) * 1L, strata = strata,
                 component = if (type == "abundance") "relative" else "total",
                 distance = if (geographic) site_distances(x$coordinates, lonlat))
  run <- function() {
    cluster <- NULL
    if (control$cores > 1L && control$repeats > 1L) {
      cluster <- withr::with_preserve_seed(
        parallel::makePSOCKcluster(min(control$cores, control$repeats)))
      on.exit(parallel::stopCluster(cluster))
      parallel::clusterCall(cluster, function(paths, rng) {
        .libPaths(paths)
        do.call(RNGkind, as.list(rng))
        NULL
      }, .libPaths(), RNGkind())
    }
    by_order <- lapply(seq_along(orders), function(i) {
      controls <- control
      controls$min_sets <- control$min_sets[i]
      strategies <- c("uniform", "species", "environmental")
      seeds <- list(reference = sample.int(.Machine$integer.max, 3L),
        pilot = stats::setNames(lapply(strategies, function(s) {
          sample.int(.Machine$integer.max, control$repeats)
        }), strategies),
        final = stats::setNames(sample.int(.Machine$integer.max, length(strategies)), strategies),
        exact = sample.int(.Machine$integer.max, 1L))
      .joint_order(inputs, orders[i], strategy, controls, seeds, cluster)
    })
    fields <- c("summary", "history", "repetitions", "audit", "reference_diagnostics")
    out <- stats::setNames(lapply(fields, function(field) {
      ans <- do.call(rbind, lapply(by_order, "[[", field))
      rownames(ans) <- NULL
      ans
    }), fields)
    out$settings <- c(control, list(order = orders, strategy = strategy, type = type,
                                   geographic = geographic, lonlat = lonlat, strata = strata, seed = seed))
    structure(out, class = "multisite_joint_sampling")
  }
  if (is.null(seed)) run() else withr::with_seed(seed, run())
}
