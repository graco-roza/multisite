# Rscript fit.R CHECKPOINTS COMMUNITY_ID ORDER
library(multisite)
root <- "docs/adaptive-sampling/information-budget/independent-validation"
source(file.path(root, "design.R"))
source(file.path(root, "common.R"))
source(file.path(root, "evaluate.R"))
ms <- asNamespace("multisite")
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
store <- args[1L]
k <- as.integer(args[3L])
p <- readRDS(file.path(store, "profiles", paste0(args[2L], ".rds")))
stopifnot(k %in% p$selection$orders)
case <- p$case
case$order <- k
case$maximum_order <- p$selection$maximum
case$max_compositional_order <- p$selection$max_compositional_order
case$original_analytical_maximum <- p$selection$original_analytical_maximum
case$id <- paste0(case$community_id, "-k", k)
targets <- validation_targets()
if (case$cohort != "calibration") {
  frozen <- readRDS(file.path(store, "frozen.rds"))
  targets <- subset(targets, key == frozen$key)
}
sim <- load_validation_community(p$case, store)
env <- sim$environment
geographic <- !is.null(sim$coordinates)
distance <- if (geographic) coords_dist(as.matrix(sim$coordinates), lonlat = TRUE)
n <- nrow(sim$community)
population <- round(choose(n, k))
tolerance <- .05
jobs <- file.path(store, "fits", case$id)
dir.create(jobs, showWarnings = FALSE, recursive = TRUE)
old_store <- Sys.getenv("MULTISITE_ANALYTICAL_CACHE")
if (nzchar(old_store)) {
  previous <- file.path(old_store, "fits", case$id)
  files <- list.files(previous, pattern = "[.]rds$", full.names = TRUE)
  files <- files[basename(files) != "forecast.rds" & !file.exists(file.path(jobs, basename(files)))]
  # Comparison fits and their reference use unchanged inputs, objective and
  # random streams. Community-level result files are regenerated for new roles.
  if (length(files)) file.copy(files, jobs)
}
pid_path <- file.path(jobs, "active")
checkpoint_status <- function(task) writeLines(task, pid_path)

environmental_pilot <- attr(p$selection$profile, "information_diagnostics")[[as.character(k)]]
planner_seed <- withr::with_seed(p$selection$pilot_seed,
  sample.int(.Machine$integer.max, length(p$selection$profile$order)))[match(k, p$selection$profile$order)]
forecasts <- checkpoint(file.path(jobs, "forecast.rds"), {
  out <- lapply(seq_len(nrow(targets)), function(j) {
    t <- targets[j, ]
    if (t$key == "supported-0.95-maximum" && !is.null(environmental_pilot)) {
      stopifnot(all(environmental_pilot$summary$model_fits == 0L))
      return(environmental_pilot)
    }
    info <- msgdum_information(sim$community, env, order = k, type = sim$type,
      coordinates = sim$coordinates, geographic = geographic, lonlat = geographic,
      target = t$target, support = if (is.na(t$support)) .95 else t$support, error = t$error,
      method = "gaussian", tolerance = tolerance, exact_limit = min(4096L, floor(.Machine$integer.max / k)),
      seed = planner_seed)
    stopifnot(all(info$summary$model_fits == 0L))
    info
  })
  setNames(out, targets$key)
})

physical <- if (file.exists("/proc/meminfo")) {
  text <- grep("^MemTotal:", readLines("/proc/meminfo"), value = TRUE)
  as.numeric(strsplit(trimws(text), "[[:space:]]+")[[1L]][2L]) * 1024
} else {
  as.numeric(system2("sysctl", c("-n", "hw.memsize"), stdout = TRUE, stderr = FALSE)[1L])
}
feasible <- function(m) is.finite(m) && m <= .Machine$integer.max %/% k &&
  (!is.finite(physical) || m * (4 * k + 32) <= physical)
budgets <- do.call(rbind, Map(function(info, key) {
  d <- info$summary
  d$key <- key
  d$budget <- pmin(population, d$recommended_sets)
  d$sampling <- if (!is.finite(d$budget)) "undetermined" else if (d$budget == population) "exact" else "random"
  d$feasibility <- if (!is.finite(d$budget)) "diagnostic_unresolved" else if (feasible(d$budget)) {
    "feasible"
  } else "storage_unresolved"
  d
}, forecasts, names(forecasts)))

initial <- matrix(seq_len(k), nrow = 1L)
base <- msgdum_design(env, initial, distance,
                      dist_range = if (geographic) ms$.pair_distance_range(distance))
template <- msgdum_position_design(base, env, "linear")
compact <- ms$.gdum_compact_design(template, base, env, distance, initial)
draw <- function(size, seed) withr::with_seed(seed, ms$uniform_model_sets_cpp(n, k, as.integer(size)))
audit_idx <- draw(8192L, case$seed + k * 12000L + 1000000L)
audit <- msgdum_position_design(msgdum_design(env, audit_idx, distance, ref = base), env, "linear")
layout <- ms$.position_layout(audit, TRUE)
X <- layout$X
full <- ms$.information_contrasts(template, 101L)
fit <- function(m, seed, label, start = NULL, exact = FALSE) {
  path <- file.path(jobs, paste0(label, ".rds"))
  checkpoint(path, {
    checkpoint_status(paste(label, format(m, scientific = FALSE), sep = ","))
    on.exit(unlink(pid_path))
    elapsed <- system.time(value <- tryCatch({
      idx <- if (exact) ms$coverage_enumerate_cpp(n, k, m) else draw(m, seed)
      compact$idx <- idx
      r <- ms$.gdum_group_response(sim$community, idx,
                                   if (sim$type == "abundance") "relative" else "total")
      stopifnot(all(r$keep))
      f <- ms$.gdum_stream_fit(compact, r$y, r$trials, NULL, ridge = 0, start = start, assessment = FALSE)
      stopifnot(all(f$strengths == 0))
      list(coefficients = f$coef, gradient = f$projected_gradient,
           convergence = if (f$converged && !f$constant) "converged" else if (f$constant) "constant" else "nonconverged")
    }, error = function(e) list(convergence = "fit_error", message = conditionMessage(e))))[["elapsed"]]
    message(case$id, " ", label, " ", value$convergence, " ", elapsed, " s")
    c(value, list(seconds = elapsed))
  })
}
start_from <- function(f) if (!is.null(f) && f$convergence == "converged") list(coef = f$coefficients)

numerical_reference <- function() {
  if (!any(budgets$feasibility == "feasible")) {
    return(list(status = "no_feasible_budget", kind = NA_character_, history = NULL))
  }
  history <- list()
  old <- list(NULL, NULL)
  m <- 32768
  repeat {
    if (feasible(population) && (k <= 3L || population <= 2 * m ||
        any(budgets$sampling == "exact" & budgets$feasibility == "feasible"))) {
      f <- fit(population, NA_integer_, "exact", start_from(old[[1L]]), exact = TRUE)
      return(list(status = f$convergence, kind = "exact", coefficients = f$coefficients,
        size = population, gap = if (f$convergence == "converged") 0 else NA_real_,
        history = do.call(rbind, c(history, list(data.frame(size = population,
          gap = if (f$convergence == "converged") 0 else NA_real_,
          status = f$convergence, seconds = f$seconds))))))
    }
    if (!feasible(m)) {
      return(list(status = "storage_unresolved", kind = "independent_pair",
                  size = m, history = do.call(rbind, history)))
    }
    f <- lapply(1:2, function(j) fit(m, case$seed + k * 120000L + 100L * as.integer(log2(m)) + j,
                                  paste("ref", m, j, sep = "-"), start_from(old[[j]])))
    status <- vapply(f, `[[`, character(1L), "convergence")
    gap <- NA_real_
    if (all(status == "converged")) {
      a <- f[[1L]]$coefficients
      b <- f[[2L]]$coefficients
      gap <- max(abs(full$matrix %*% (a - b)), abs(plogis(X %*% a) - plogis(X %*% b)))
    }
    history[[length(history) + 1L]] <- data.frame(size = m, gap = gap,
      status = paste(status, collapse = "/"), seconds = sum(vapply(f, `[[`, numeric(1L), "seconds")))
    if (is.finite(gap) && gap <= .01) {
      return(list(status = "converged", kind = "independent_pair", coefficients = (a + b) / 2,
                  size = m, gap = gap, history = do.call(rbind, history)))
    }
    if (any(status == "fit_error")) {
      return(list(status = "reference_fit_error", kind = "independent_pair", size = m,
                  reason = f[[which(status == "fit_error")[1L]]]$message,
                  history = do.call(rbind, history)))
    }
    old <- f
    m <- 2 * m
  }
}
ref <- checkpoint(file.path(jobs, "reference.rds"), numerical_reference())
curves <- lapply(forecasts, function(info) {
  if (!is.null(info$support) && nrow(info$support)) {
    validation_auc_curves(audit, env, distance, info$support, info$summary$error, ms)
  }
})
mass <- do.call(rbind, lapply(names(curves), function(key) {
  d <- curves[[key]]
  if (length(d)) cbind(forecasts[[key]]$support, key,
                       audit_mass = vapply(d, `[[`, numeric(1L), "realised_mass"))
}))

metrics <- function(f, budget, j, exact) {
  identity <- data.frame(budget = budget, repetition = if (exact) 0L else j, exact = exact,
                         convergence = f$convergence, seconds = f$seconds)
  if (f$convergence != "converged") {
    return(list(score = cbind(identity, key = targets$key, pass = FALSE, error = NA_real_,
      full_curve_pass = FALSE, full_max = NA_real_, prediction_RMSE = NA_real_,
      prediction_max = NA_real_, importance_pairs = NA_integer_, importance_rank_agreement = NA_real_,
      position_direction_agreement = NA_real_, magnitude_max_error = NA_real_)))
  }
  b <- f$coefficients
  beta <- ref$coefficients
  full_max <- max(abs(full$matrix %*% (b - beta)))
  delta <- drop(plogis(X %*% b) - plogis(X %*% beta))
  terms <- effect_metrics(full, beta, b)
  imp <- importance_metrics(predictor_contribution(X, layout, audit$vars, beta),
                            predictor_contribution(X, layout, audit$vars, b))
  direction <- with(terms, effect == "position" & reference_meaningful)
  err <- vapply(seq_len(nrow(targets)), function(i) {
    match_target <- targets[i, ]
    if (match_target$target == "full") return(full_max)
    if (match_target$target == "prediction") return(max(abs(delta)))
    c <- curves[[match_target$key]]
    if (!length(c)) return(NA_real_)
    max(vapply(c, function(z) {
      v <- drop(z$B %*% (b[z$columns] - beta[z$columns]))
      if (match_target$error == "rms") sqrt(mean(v^2)) else max(abs(v))
    }, numeric(1L)))
  }, numeric(1L))
  score <- cbind(identity, key = targets$key, pass = is.finite(err) & err <= tolerance, error = err,
    full_curve_pass = full_max <= tolerance, full_max, prediction_RMSE = sqrt(mean(delta^2)),
    prediction_max = max(abs(delta)), importance_pairs = imp$pairs,
    importance_rank_agreement = imp$rank_agreement,
    position_direction_agreement = if (any(direction)) {
      mean(terms$reference_direction[direction] == terms$fitted_direction[direction])
    } else NA_real_, magnitude_max_error = max(terms$magnitude_error))
  list(score = score, effects = cbind(identity, terms), importance = cbind(identity, imp$terms),
       coefficients = cbind(identity, coefficient = names(b), value = unname(b), reference = unname(beta)))
}

result <- file.path(store, "results", paste0(case$id, ".rds"))
invisible(checkpoint(result, {
  done <- list()
  if (ref$status == "converged") {
    m <- sort(unique(budgets$budget[budgets$feasibility == "feasible"]))
    for (j in seq_len(10L)) {
      warm <- NULL
      for (size in m) {
        exact <- size == population
        if (exact && j > 1L) next
        label <- if (exact) "exact" else paste("fit", format(size, scientific = FALSE, trim = TRUE), j, sep = "-")
        f <- fit(size, case$seed + k * 160000L + 2200000L + j, label, start_from(warm), exact)
        if (f$convergence == "converged") warm <- f
        done[[length(done) + 1L]] <- metrics(f, size, j, exact)
      }
    }
  }
  record <- function(name) do.call(rbind, lapply(done, `[[`, name))
  list(case = case, budgets = budgets, audit_mass = mass, reference = ref,
       scores = record("score"), effects = record("effects"), importance = record("importance"),
       coefficients = record("coefficients"))
}))
