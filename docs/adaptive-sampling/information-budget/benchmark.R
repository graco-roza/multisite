# Rscript docs/adaptive-sampling/information-budget/benchmark.R CHECKPOINTS development [ABCD]
# Rscript docs/adaptive-sampling/information-budget/benchmark.R CHECKPOINTS calibrate
# Rscript docs/adaptive-sampling/information-budget/benchmark.R CHECKPOINTS independent [ABCD]
# Rscript docs/adaptive-sampling/information-budget/benchmark.R CHECKPOINTS report
library(multisite)
args <- commandArgs(TRUE)
stopifnot(length(args) %in% c(2L, 3L))
checkpoint <- normalizePath(args[1L], mustWork = FALSE)
stage <- match.arg(args[2L], c("development", "calibrate", "independent", "report"))
scenarios <- if (length(args) == 3L) strsplit(args[3L], "")[[1L]] else LETTERS[1:4]
stopifnot(all(scenarios %in% LETTERS[1:4]))
dir.create(checkpoint, recursive = TRUE, showWarnings = FALSE)
output <- "docs/adaptive-sampling/information-budget"
source(file.path(output, "simulate.R"))
ms <- asNamespace("multisite")
cap <- 262144L
tolerance <- .05
multipliers <- c(.1, .25, .5, 1, 2, 4)
repetitions <- 5L
baseline_safety <- 2
calibration_path <- file.path(checkpoint, "calibration.rds")

write_checkpoint <- function(x, file) {
  tmp <- tempfile(tmpdir = dirname(file))
  on.exit(unlink(tmp))
  saveRDS(x, tmp)
  stopifnot(file.rename(tmp, file))
}
write_csv <- function(x, name) {
  utils::write.csv(x, file.path(output, paste0(name, ".csv")), row.names = FALSE)
}

groups <- function(n, k, m, seed) {
  withr::with_seed(seed, ms$uniform_model_sets_cpp(n, k, as.integer(m)))
}

make_model_tools <- function(sim, k) {
  x <- sim$community
  env <- sim$environment
  n <- nrow(x)
  idx <- matrix(seq_len(k), nrow = 1L)
  base <- msgdum_design(env, idx)
  template <- msgdum_position_design(base, env, "linear")
  compact <- ms$.gdum_compact_design(template, base, env, NULL, idx)
  contrasts <- ms$.information_contrasts(template, 101L)
  make_design <- function(idx) {
    if (nrow(idx) < 32768L) return(msgdum_position_design(msgdum_design(env, idx, ref = base), env, "linear"))
    design <- compact
    design$idx <- idx
    design
  }
  response <- function(idx) {
    r <- ms$.gdum_group_response(x, idx, "relative")
    stopifnot(all(r$keep), all(r$trials == 1))
    r$y
  }
  reference_exact <- k %in% c(2L, 3L)
  total <- round(choose(n, k))
  exact_idx <- if (reference_exact) ms$coverage_enumerate_cpp(n, k, total)
  eval_idx <- if (reference_exact) exact_idx else groups(n, k, 65536L, 90051L + k)
  evaluation <- make_design(eval_idx)
  observed <- response(eval_idx)
  w <- rep(1 / length(observed), length(observed))
  null <- ms$.binom_dev(observed, rep(mean(observed), length(observed)), w)

  fit <- function(idx, start = NULL) {
    warnings <- character()
    elapsed <- system.time(value <- tryCatch(withCallingHandlers({
      y <- response(idx)
      d <- make_design(idx)
      stopifnot(identical(d$basis, template$basis))
      engine <- if (inherits(d, "ugdm_compact_position_design")) {
        ms$.gdum_stream_fit(d, y, trials = NULL, sampling_weights = NULL,
                            ridge = 0, start = start, assessment = FALSE)
      } else {
        msgdum_fit_position(d, y, ridge = 0, start = start)
      }
      finite <- all(is.finite(engine$coef))
      status <- if (!finite) "nonfinite" else if (isTRUE(engine$constant)) "constant" else
        if (!isTRUE(engine$converged)) "nonconverged" else "converged"
      effects <- if (finite) drop(contrasts$matrix %*% engine$coef)
      predicted <- if (finite) msgdum_predict(engine, evaluation)
      list(engine = engine, effects = effects, status = status,
           D2 = if (finite && null > 0) 1 - ms$.binom_dev(observed, predicted, w) / null else NA_real_,
           RMSE = if (finite) sqrt(mean((observed - predicted)^2)) else NA_real_)
    }, warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = function(e) {
      list(engine = NULL, effects = NULL, status = "error", D2 = NA_real_, RMSE = NA_real_,
           error = conditionMessage(e))
    }))[["elapsed"]]
    value$seconds <- unname(elapsed)
    value$warnings <- paste(warnings, collapse = " | ")
    value
  }
  probability_check <- function(engine, seed) {
    idx <- groups(n, k, 4096L, seed)
    d <- make_design(idx)
    y <- response(idx)
    p <- msgdum_predict(engine, d)
    X <- ms$.position_layout(d, FALSE)$X
    intercept <- ms$.information_pilot(X, y, rep(1, length(y)), contrasts)
    fitted <- ms$.information_pilot(X, y, rep(1, length(y)), contrasts, working = p)
    terms <- unique(contrasts$grid[c("effect", "predictor")])
    data.frame(terms, probability_range = diff(range(p)),
               intercept_variance = if (!is.null(intercept$variance)) intercept$variance else NA_real_,
               fitted_probability_variance = if (!is.null(fitted$variance)) fitted$variance else NA_real_)
  }
  list(fit = fit, exact_idx = exact_idx, total = total, grid = contrasts$grid,
       reference_exact = reference_exact, probability_check = probability_check)
}

validate_condition <- function(sim, k, safety, sim_seed) {
  first <- proc.time()[["elapsed"]]
  tools <- make_model_tools(sim, k)
  plan <- msgdum_information(sim$community, sim$environment, order = k,
                             pilot_sets = 4096L, tolerance = tolerance,
                             level = .95, safety = safety, exact_limit = 0, seed = 123)
  stopifnot(plan$summary$model_fits == 0L)
  exact_fit <- if (tools$reference_exact) tools$fit(tools$exact_idx)
  reference <- if (tools$reference_exact) list(exact_fit) else
    lapply(1:4, function(j) tools$fit(groups(nrow(sim$community), k, cap, sim_seed + 20000L + j)))
  good <- vapply(reference, function(x) x$status == "converged", logical(1))
  center <- if (all(good)) rowMeans(do.call(cbind, lapply(reference, `[[`, "effects")))
  disagreement <- if (all(good)) {
    max(vapply(reference, function(x) max(abs(x$effects - center)), numeric(1)))
  } else NA_real_
  # Require each approximate reference within half the tolerance of its consensus.
  # By the triangle inequality two such references differ by at most the full tolerance.
  reference_status <- if (!all(good) || disagreement > tolerance / 2) {
    "reference_unresolved"
  } else if (tools$reference_exact) "exact" else "approximate"

  model_rows <- effects <- list()
  predicted <- plan$summary$recommended_sets
  requested <- ceiling(predicted * multipliers)
  enumerate <- is.finite(requested) & requested >= tools$total &
    tools$total <= cap
  actual <- ifelse(enumerate, tools$total, requested)
  feasible <- is.finite(actual) & actual <= cap
  distinct <- unique(actual[feasible])
  distinct <- sort(distinct)
  exact_result <- if (any(enumerate)) exact_fit

  add_result <- function(fit, budget, rep, exact) {
    error <- if (!is.null(fit$effects) && !is.null(center)) abs(fit$effects - center)
    valid <- fit$status == "converged" && reference_status != "reference_unresolved"
    model_rows[[length(model_rows) + 1L]] <<- data.frame(
      budget = budget, replicate = rep, exact = exact, fit_status = fit$status,
      fit_seconds = fit$seconds, D2 = fit$D2, RMSE = fit$RMSE,
      max_error = if (length(error)) max(error) else NA_real_,
      max_position_error = if (length(error)) max(error[tools$grid$effect == "position"]) else NA_real_,
      max_spread_error = if (length(error)) max(error[tools$grid$effect == "spread"]) else NA_real_,
      pass = if (reference_status == "reference_unresolved") NA else valid && max(error) <= tolerance,
      warnings = fit$warnings, error = if (is.null(fit$error)) "" else fit$error)
    if (length(error)) {
      d <- aggregate(error ~ effect + predictor,
                     data = data.frame(tools$grid, error = error), FUN = max)
      effects[[length(effects) + 1L]] <<- cbind(budget = budget, replicate = rep, d)
    }
  }

  for (m in distinct) {
    if (m == tools$total) add_result(exact_result, m, 0L, TRUE)
  }
  random <- distinct[distinct != tools$total]
  # Keep converged fit scores for unresolved references without assigning a pass.
  if (length(random)) {
    for (j in seq_len(repetitions)) {
      idx <- groups(nrow(sim$community), k, max(random), sim_seed + 10000L + j)
      warm <- NULL
      for (m in random) {
        fit <- tools$fit(idx[seq_len(m), , drop = FALSE], warm)
        add_result(fit, m, j, FALSE)
        if (fit$status == "converged") warm <- fit$engine
      }
    }
  }
  grid <- data.frame(
    multiplier = multipliers, requested = requested, actual = actual, exact = enumerate,
    status = ifelse(!is.finite(requested), "diagnostic_unresolved",
      ifelse(!feasible, "computationally_unresolved",
        ifelse(reference_status == "reference_unresolved", "reference_unresolved", "eligible")))
  )
  nutrition <- colSums(sim$community > 0)
  list(
    design = cbind(plan$summary, seed = sim_seed, safety = safety, reference_status = reference_status,
                   reference_disagreement = disagreement, reference_converged = sum(good),
                   reference_fits = length(reference), gradient_strength = sim$strength,
                   median_richness = median(rowSums(sim$community > 0)),
                   median_occupancy = median(nutrition),
                   max_abs_corr = max(abs(cor(sim$environment)[upper.tri(cor(sim$environment))])),
                   collinearity = kappa(cor(sim$environment), exact = TRUE),
                   total_seconds = proc.time()[["elapsed"]] - first),
    ecology = data.frame(species = colnames(sim$community), occupancy = nutrition),
    richness = data.frame(site = seq_len(nrow(sim$community)), richness = rowSums(sim$community > 0)),
    terms = plan$terms, pilots = plan$pilots, grid = grid,
    fits = do.call(rbind, model_rows), effects = do.call(rbind, effects),
    working_probability = if (stage == "independent" && reference_status != "reference_unresolved") {
      tools$probability_check(reference[[1L]]$engine, sim_seed + 30400L)
    },
    references = do.call(rbind, lapply(seq_along(reference), function(j) {
      r <- reference[[j]]
      data.frame(replicate = j, status = r$status, seconds = r$seconds,
                 disagreement = if (length(center) && length(r$effects)) max(abs(r$effects - center)) else NA_real_,
                 warnings = r$warnings)
    }))
  )
}

if (stage %in% c("development", "independent")) {
  safety <- if (stage == "development") baseline_safety else readRDS(calibration_path)$safety
  seed_base <- if (stage == "development") 100000L else 600000L
  for (scenario in scenarios) {
    for (community_number in seq_len(5L)) {
      seed <- seed_base + 100L * match(scenario, LETTERS) + community_number
      sim <- simulate_information_community(scenario, seed)
      for (k in c(2L, 3L, 6L)) {
        id <- sprintf("%s-%s%d-k%d", stage, scenario, community_number, k)
        path <- file.path(checkpoint, paste0(id, ".rds"))
        if (file.exists(path)) {
          saved <- readRDS(path)
          if (isTRUE(saved$complete_grid)) next
          needed <- subset(saved$grid, is.finite(actual) & !exact & actual <= cap)
          if (!nrow(needed) || saved$design$reference_status != "reference_unresolved") next
        }
        message(id)
        result <- validate_condition(sim, k, safety, seed)
        result$id <- data.frame(cohort = stage, scenario = scenario,
                                community = community_number, order = k)
        result$complete_grid <- TRUE
        write_checkpoint(result, path)
        message("  ", result$design$status, " | forecast ", result$design$recommended_sets,
                " | reference ", result$design$reference_status, " | seconds ",
                sprintf("%.2f", result$design$total_seconds))
      }
    }
  }
} else source(file.path(output, "report.R"), local = TRUE)
