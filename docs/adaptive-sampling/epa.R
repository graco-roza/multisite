# Worker for run.py. All random streams are specified before data-dependent draws.
args <- commandArgs(TRUE)
stopifnot(length(args) >= 3L)
stage <- args[1L]
out <- normalizePath(args[2L], mustWork = TRUE)
split <- as.integer(args[3L])
library(multisite)
data(epa_lakes)

orders <- c(2L, 3L, 5L, 8L)
fixed <- c(3000L, 10000L, 30000L, 100000L, 300000L)
limits <- as.integer(Sys.getenv("MULTISITE_BENCHMARK_MAX", "300000"))
stopifnot(limits >= max(fixed))
reference_n <- 100000L
design_audit_n <- 2000L
targets <- expand.grid(tolerance = c(.10, .25, .50), target = c(.90, .95, .99))
env <- log10(epa_lakes$environment[c("TP", "TN", "Chla")])
community <- epa_lakes$community
site_split <- withr::with_seed(18457, replicate(5L,
  sort(sample.int(nrow(env), round(.7 * nrow(env)))), simplify = FALSE))
train <- site_split[[split]]
test <- setdiff(seq_len(nrow(env)), train)
environment <- env[train, , drop = FALSE]
n <- length(train)
scaling <- multisite:::.coverage_scaling(environment)

draw <- function(size, k, n, seed) withr::with_seed(seed, {
  total <- round(choose(n, k))
  if (size >= total) multisite:::coverage_enumerate_cpp(n, k, total)
  else multisite:::coverage_draw_cpp(multisite:::coverage_sampler_cpp(n, k, lchoose(n, k)), size)
})
reference <- function(k, n, seed) withr::with_seed(seed,
  multisite:::coverage_reference_cpp(n, k, reference_n))
raw_space <- function(sets) multisite:::.coverage_space(scaling$environment, sets)
nearest <- multisite:::.coverage_nearest
seeds <- function(k) 70000L + split * 10000L + k * 100L

# Estimate all nine stopping budgets from one uniform path. Changing a
# tolerance or a target can change the stopping time but never the proposals.
calibration_path <- function(k, ref, audit, seed, total) {
  limit <- min(total, limits)
  reference_space <- raw_space(ref)
  audit_space <- raw_space(audit)
  if (k == 2L && total <= limit) return(list(
    table = transform(targets, budget = total, coverage = 1, audit = 1, site_coverage = 1,
                      termination = "complete_enumeration")))
  withr::with_seed(seed, {
    stream <- multisite:::coverage_sampler_cpp(n, k, lchoose(n, k))
    budget <- 3000L
    seen <- matrix(integer(), 0L, k)
    sampled <- NULL
    best <- rep(Inf, nrow(ref))
    participation <- integer(n)
    previous <- rep(NA_real_, nrow(targets))
    stable <- integer(nrow(targets))
    decision <- transform(targets, budget = NA_real_, coverage = NA_real_, audit = NA_real_,
                          site_coverage = NA_real_, termination = NA_character_)
    repeat {
      batch <- multisite:::coverage_draw_cpp(stream, budget - nrow(seen))
      seen <- rbind(seen, batch)
      batch_space <- raw_space(batch)
      sampled <- rbind(sampled, batch_space)
      participation <- participation + tabulate(batch, n)
      proportion <- mean(participation > 0)
      best <- pmin(best, nearest(batch_space, reference_space))
      current <- vapply(targets$tolerance, function(t) mean(best <= t), numeric(1L))
      gain <- current - previous
      stable <- ifelse(!is.na(gain) & abs(gain) <= .005, stable + 1L, 0L)
      previous <- current
      take <- which(is.na(decision$budget) & ((current >= targets$target & proportion == 1 &
                                               stable >= 2L) | budget >= limit))
      if (length(take)) {
        decision$budget[take] <- budget
        decision$coverage[take] <- current[take]
        decision$site_coverage[take] <- proportion
        decision$termination[take] <- ifelse(current[take] >= targets$target[take] &
          proportion == 1 & stable[take] >= 2L, "coverage_convergence", "maximum_budget")
      }
      if (!anyNA(decision$budget)) break
      budget <- min(limit, budget * 2)
    }
    # Audit is evaluated for the selected prefixes after the whole path is settled.
    for (count in unique(decision$budget)) {
      rows <- which(decision$budget == count)
      dist <- nearest(sampled[seq_len(count), , drop = FALSE], audit_space)
      decision$audit[rows] <- vapply(decision$tolerance[rows], function(t) mean(dist <= t), numeric(1))
    }
    failed <- decision$termination == "coverage_convergence" & decision$audit < decision$target
    decision$termination[failed] <- "audit_coverage_failed"
    list(table = decision, sets = seen)
  })
}

if (stage == "plan") {
  previous <- 3000L
  for (k in orders) {
    total <- round(choose(n, k))
    s <- seeds(k)
    ref <- reference(k, n, s + 1L)
    audit <- reference(k, n, s + 2L)
    start <- proc.time()[["elapsed"]]
    grid <- calibration_path(k, ref, audit, s + 3L, total)
    calibration_elapsed <- proc.time()[["elapsed"]] - start
    carry_min <- min(previous, limits)
    sample_one <- function(strategy, minimum) {
      begin <- proc.time()[["elapsed"]]
      result <- msgdum_sampling(environment, k, repeats = 1L, min_sets = minimum, max_sets = limits,
        reference_sets = reference_n, strategy = strategy, seed = s + 4L,
        transformed = FALSE)$results[[1L]]
      list(result = result, elapsed = proc.time()[["elapsed"]] - begin)
    }
    default_sampler <- sample_one("uniform", 3000L)
    carry <- if (carry_min == 3000L) default_sampler else sample_one("uniform", carry_min)
    targeted <- sample_one("space_filling", 3000L)
    previous <- carry$result$n_sets
    cal <- transform(grid$table, split = split, order = k)
    fit_grid <- unique(grid$table$budget)
    base <- data.frame(case = paste0("fixed_", fixed), size = pmin(fixed, total),
                       engine = "fixed")
    if (k == 2L) base <- rbind(base, data.frame(case = "exact_pairwise", size = total, engine = "fixed"))
    a <- default_sampler$result
    b <- carry$result
    plan <- rbind(base,
      data.frame(case = c("adaptive_fresh", "adaptive_stopped", "nondecreasing_fresh"),
        size = c(a$n_sets, a$n_sets, b$n_sets), engine = c("fresh", "stopped", "carry")),
      data.frame(case = sprintf("calibration_fresh_%.0f", fit_grid), size = fit_grid, engine = "calibration"))
    plan$key <- sprintf("%s-%.0f", plan$engine, plan$size)
    # Enumeration represents the same population regardless of strategy.
    plan$key[plan$size == total] <- sprintf("fixed-%.0f", total)
    plan$engine[plan$size == total] <- "fixed"
    plan$split <- split
    plan$order <- k
    write.csv(plan, file.path(out, sprintf("plan-%d-%d.csv", split, k)), row.names = FALSE)
    write.csv(cal, file.path(out, sprintf("calibration-%d-%d.csv", split, k)), row.names = FALSE)
    write.csv(rbind(
      transform(a$history, strategy = "adaptive_uniform", split = split, elapsed = default_sampler$elapsed),
      transform(b$history, strategy = "nondecreasing_uniform", split = split, elapsed = carry$elapsed),
      transform(targeted$result$history, strategy = "space_filling", split = split, elapsed = targeted$elapsed)),
      file.path(out, sprintf("history-%d-%d.csv", split, k)), row.names = FALSE)
    common_audit <- raw_space(audit)
    audit_result <- function(z, strategy, elapsed) {
      distance <- if (z$exact) rep(0, nrow(audit)) else nearest(raw_space(z$sets), common_audit)
      fresh <- if (z$exact) distance else nearest(raw_space(z$fresh_sets), common_audit)
      data.frame(split = split, order = k, strategy = strategy, budget = z$n_sets,
        reference_coverage = z$coverage, internal_audit_coverage = z$audit_coverage,
        common_audit_coverage = mean(distance <= .25), fresh_audit = mean(fresh <= .25),
        site_coverage = z$site_coverage, min_participation = min(z$participation),
        median_participation = median(z$participation), max_participation = max(z$participation),
        termination = z$termination, elapsed = elapsed)
    }
    write.csv(rbind(audit_result(a, "adaptive_uniform", default_sampler$elapsed),
      audit_result(b, "nondecreasing_uniform", carry$elapsed),
      audit_result(targeted$result, "space_filling", targeted$elapsed)),
      file.path(out, sprintf("selection-%d-%d.csv", split, k)), row.names = FALSE)
    saveRDS(list(pilot = a$sets, fresh = a$fresh_sets, carry = b$fresh_sets,
                 calibration_elapsed = calibration_elapsed),
      file.path(out, sprintf("sets-%d-%d.rds", split, k)))
    cat("planned split", split, "order", k, "with", length(unique(plan$key)), "distinct fits\n")
    flush.console()
  }
}

if (stage == "fit") {
  k <- as.integer(args[4L])
  size <- as.integer(args[5L])
  engine <- args[6L]
  key <- paste(split, k, engine, size, sep = "-")
  start <- proc.time()[["elapsed"]]
  s <- seeds(k)
  sets <- switch(engine,
    fixed = draw(size, k, n, s + 5L),
    calibration = draw(size, k, n, s + 8L + size),
    readRDS(file.path(out, sprintf("sets-%d-%d.rds", split, k)))[[if (engine == "stopped")
      "pilot" else engine]])
  stopifnot(nrow(sets) == size)
  audit <- reference(k, n, s + 2L)
  validation <- draw(10000L, k, length(test), s + 6L)
  x_train <- community[train, , drop = FALSE]
  x_test <- community[test, , drop = FALSE]
  env_test <- env[test, , drop = FALSE]
  response <- msgdum_component_response(x_train, sets)
  observed <- msgdum_component_response(x_test, validation)

  design <- msgdum_component_design(environment, sets)
  evaluation <- msgdum_component_design(env_test, validation, reference = design)
  core <- multisite:::.coverage_fit_matrix
  X <- core(design)
  Z <- core(evaluation)
  sv <- svd(X, nu = 0L, nv = 0L)$d
  rank <- sum(sv > max(dim(X)) * .Machine$double.eps * sv[1L])
  condition <- if (rank == ncol(X)) sv[1L] / tail(sv, 1L) else Inf
  if (size == round(choose(n, k))) {
    raw_distance <- transformed_distance <- 0
  } else {
    raw_distance <- nearest(raw_space(sets), raw_space(audit))
    audit_design <- msgdum_component_design(environment, audit[seq_len(design_audit_n), ],
                                           reference = design)
    transformed_distance <- nearest(X[, -1L, drop = FALSE], core(audit_design)[, -1L, drop = FALSE])
  }
  metrics <- multisite:::.coverage_metrics
  raw <- metrics(raw_distance, .25)
  transformed <- metrics(transformed_distance, .25)
  info <- data.frame(split = split, order = k, engine = engine, budget = size,
    raw_coverage = raw[["coverage"]], raw_q95 = raw[["q95_distance"]],
    transformed_coverage = transformed[["coverage"]], transformed_q95 = transformed[["q95_distance"]],
    design_rank = rank, design_columns = ncol(X), design_condition = condition)
  participation <- tabulate(sets, n)
  info$site_coverage <- mean(participation > 0)
  info$min_participation <- min(participation)
  info$median_participation <- median(participation)
  info$max_participation <- max(participation)
  # A separate response object preserves the high-level abundance response
  # convention, including its numerical clipping and working weights.
  y <- msgdum_response(x_train, sets, "relative")
  ytest <- msgdum_response(x_test, validation, "relative")
  total <- msgdum_fit_position(design, y$y, trials = y$trials, ridge = .001)
  components <- msgdum_fit_components(design, response, ridge = .001)
  total_predict <- function(d) msgdum_predict(total, d)
  component_predict <- function(d) msgdum_predict_components(components, d)
  train_total <- list(response = y$y, trials = y$trials, weights = rep(1, size))
  valid_total <- list(response = ytest$y, trials = ytest$trials, weights = rep(1, nrow(validation)))
  train_parts <- list(response = response, weights = rep(1, size))
  valid_parts <- list(response = observed, weights = rep(1, nrow(validation)))
  score <- multisite:::.msgdum_scores
  prediction_total <- total_predict(evaluation)
  prediction_parts <- component_predict(evaluation)
  valid_scores <- list(total = score(train_total, prediction_total, valid_total),
                       components = score(train_parts, prediction_parts, valid_parts))
  make_score <- function(train, validation, architecture, converged) {
    data.frame(model = architecture, component = train$component, train_D2 = train$D2,
      train_RMSE = train$RMSE, validation_D2 = validation$D2, validation_RMSE = validation$RMSE,
      converged = converged)
  }
  scores <- rbind(
    make_score(score(train_total, total_predict(design)), valid_scores$total, "total",
               total$converged),
    make_score(score(train_parts, component_predict(design)), valid_scores$components, "components",
               components$converged))

  # Predictive importance uses the change in validation D2 after site-level
  # permutation. All budgets share the permutations and validation groups.
  importance <- withr::with_seed(s + 7L, do.call(rbind, lapply(names(env_test), function(p) {
    do.call(rbind, lapply(seq_len(5L), function(repetition) {
      altered <- env_test
      altered[[p]] <- sample(altered[[p]])
      permuted <- msgdum_component_design(altered, validation, reference = design)
      t <- score(train_total, total_predict(permuted), valid_total)
      c <- score(train_parts, component_predict(permuted), valid_parts)
      data.frame(predictor = p, permutation = repetition, model = c("total", rep("components", nrow(c))),
        component = c(t$component, c$component),
        importance = c(valid_scores$total$D2 - t$D2, valid_scores$components$D2 - c$D2))
    }))
  })))
  parts <- lapply(components$fits, function(f) {
    stats::setNames(drop(components$transform %*% f$coef), colnames(X))
  })
  names(parts) <- paste0("coherent_", names(parts))
  coefs <- c(list(total = total$coef), parts)
  coef_data <- do.call(rbind, lapply(names(coefs), function(id) {
    data.frame(fit = id, term = names(coefs[[id]]), value = unname(coefs[[id]]))
  }))
  # Compare spline contributions on the same observed validation
  # configurations using a fixed set of 500 evaluation rows.
  indices <- unique(round(seq(1, nrow(Z), length.out = 500)))
  a <- multisite:::.position_layout(design, TRUE)
  curves <- do.call(rbind, lapply(names(coefs), function(id) {
    do.call(rbind, lapply(seq_along(design$vars), function(j) {
      group <- (j - 1L) * 3L + seq_len(3L)
      do.call(rbind, lapply(c("spread", "position"), function(term) {
        columns <- if (term == "spread") a$dir[group] else a$pos[group]
        data.frame(fit = id, predictor = design$vars[j], term = term, row = indices,
                   value = drop(Z[indices, columns, drop = FALSE] %*% coefs[[id]][columns]))
      }))
    }))
  }))
  info$runtime_seconds <- proc.time()[["elapsed"]] - start
  saveRDS(list(info = info, scores = scores, importance = importance, coefficients = coef_data,
               spline_contributions = curves), file.path(out, paste0("fit-", key, ".rds")))
}
