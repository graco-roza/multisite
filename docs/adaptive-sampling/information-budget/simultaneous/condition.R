# Rscript condition.R CHECKPOINTS COHORT CONDITION_ID
library(multisite)
root <- "docs/adaptive-sampling/information-budget/simultaneous"
source(file.path(root, "design.R"))
ms <- asNamespace("multisite")
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
store <- args[1L]
cohort <- args[2L]
id <- args[3L]
safety_values <- c(.5, .75, 1, 1.5, 2, 3, 4)
plans <- readRDS(file.path(store, paste0("plans-", cohort, ".rds")))
entry <- plans[[match(id, vapply(plans, function(p) p$scenario$id, character(1)))]]
case <- entry$scenario
selected <- if (cohort != "development") readRDS(file.path(store, "frozen.rds")) else NULL
sim <- if (is.null(entry$data_path)) simulate_simultaneous(case, case$seed) else readRDS(entry$data_path)
type <- if (is.null(sim$type)) "abundance" else sim$type
distance <- if (!is.null(sim$coordinates)) coords_dist(as.matrix(sim$coordinates), lonlat = TRUE)
factors <- if (cohort == "empirical") c(.5, 1, 2, 4) else 1
x <- sim$community
env <- sim$environment
k <- case$order
n <- nrow(x)
total <- round(choose(n, k))
tol <- .05
reference_tolerance <- .01
out <- file.path(store, paste0(id, ".rds"))
active <- file.path(store, paste0(id, ".active"))
checkpoints <- file.path(store, "fits", id)
dir.create(checkpoints, recursive = TRUE, showWarnings = FALSE)

save_checkpoint <- function(object, path) {
  tmp <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(tmp))
  saveRDS(object, tmp)
  stopifnot(file.rename(tmp, path))
}
host_memory <- function() {
  if (file.exists("/proc/meminfo")) {
    line <- grep("^MemTotal:", readLines("/proc/meminfo"), value = TRUE)
    return(as.numeric(strsplit(trimws(line), "[[:space:]]+")[[1L]][2L]) * 1024)
  }
  as.numeric(system2("sysctl", c("-n", "hw.memsize"), stdout = TRUE, stderr = FALSE)[1L])
}
bytes <- host_memory()
# These groups, responses and two simultaneous working-weight vectors must fit.
feasible <- function(m) is.finite(m) && m <= .Machine$integer.max %/% k &&
  (!is.finite(bytes) || m * (4 * k + 24) <= bytes)

budgets <- do.call(rbind, lapply(entry$summaries$method, function(method_name) {
  s <- if (is.null(selected)) safety_values else selected$safety[selected$method == method_name]
  if (!length(s)) return(NULL)
  d <- subset(entry$summaries, method == method_name)
  raw <- max(subset(entry$terms, method == method_name)$raw_required_sets)
  forecast <- if (d$status == "extrapolated") pmax(4096, ceiling(s * raw)) else rep(NA_real_, length(s))
  s <- rep(s, each = length(factors))
  scale <- rep(factors, length.out = length(s))
  forecast <- pmax(4096, ceiling(rep(forecast, each = length(factors)) * scale))
  budget <- pmin(total, forecast)
  data.frame(method = method_name, safety = s, budget_factor = scale, forecast, budget,
             sampling = ifelse(budget == total, "exact", "random"),
             status = vapply(budget, function(m) {
               if (!is.finite(m)) "diagnostic_unresolved" else if (feasible(m)) "feasible" else "storage_unresolved"
             }, character(1L)))
}))

draw <- function(m, seed) withr::with_seed(seed, ms$uniform_model_sets_cpp(n, k, as.integer(m)))
initial <- matrix(seq_len(k), nrow = 1L)
base <- msgdum_design(env, initial, distance,
                      dist_range = if (!is.null(distance)) ms$.pair_distance_range(distance))
template <- msgdum_position_design(base, env, "linear")
compact <- ms$.gdum_compact_design(template, base, env, distance, initial)
contrasts <- ms$.information_contrasts(template, 101L)
design_for <- function(idx) {
  d <- compact
  d$idx <- idx
  d
}
response_for <- function(idx) {
  r <- ms$.gdum_group_response(x, idx, if (type == "abundance") "relative" else "total")
  stopifnot(all(r$keep))
  r
}
eval_idx <- draw(min(total, 65536), case$seed + k * 10000L)
evaluation <- design_for(eval_idx)
test_response <- response_for(eval_idx)
observed <- test_response$y
weights <- test_response$trials / sum(test_response$trials)
null <- ms$.binom_dev(observed, rep(weighted.mean(observed, weights), length(observed)), weights)

run_fit <- function(m, seed, tag, start = NULL, exact = FALSE) {
  path <- file.path(checkpoints, paste0(tag, ".rds"))
  if (file.exists(path)) return(readRDS(path))
  writeLines(paste(tag, format(m, scientific = FALSE), sep = ","), active)
  on.exit(unlink(active))
  warnings <- character()
  elapsed <- system.time(value <- tryCatch(withCallingHandlers({
    # Re-seeding each independent path produces exactly the same nested prefix.
    idx <- if (exact) ms$coverage_enumerate_cpp(n, k, m) else draw(m, seed)
    d <- design_for(idx)
    response <- response_for(idx)
    engine <- ms$.gdum_stream_fit(d, response$y, trials = response$trials, sampling_weights = NULL,
                                  ridge = 0, start = start, assessment = FALSE)
    stopifnot(all(engine$strengths == 0))
    effects <- drop(contrasts$matrix %*% engine$coef)
    status <- if (!all(is.finite(effects))) "nonfinite" else if (isTRUE(engine$constant)) {
      "constant"
    } else if (isTRUE(engine$converged)) "converged" else "nonconverged"
    fit <- if (all(is.finite(effects))) msgdum_predict(engine, evaluation)
    list(engine = engine, effects = effects, status = status, error = "",
         D2 = if (length(fit) && null > 0) 1 - ms$.binom_dev(observed, fit, weights) / null else NA_real_,
         RMSE = if (length(fit)) sqrt(mean((fit - observed)^2)) else NA_real_)
  }, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) {
    list(engine = NULL, effects = NULL, status = "error", error = conditionMessage(e),
         D2 = NA_real_, RMSE = NA_real_)
  }))[["elapsed"]]
  value$seconds <- unname(elapsed)
  value$warnings <- paste(warnings, collapse = " | ")
  save_checkpoint(value, path)
  message(id, " ", tag, " ", value$status, " ", round(value$seconds, 2), " s")
  gc()
  value
}

reference <- function() {
  # Pair/triplet populations readily fit the exact path at the tested sizes.
  # At higher order, enumerate when cheaper than the next two independent draws.
  m <- 32768
  previous <- vector("list", 2L)
  history <- list()
  repeat {
    exact <- feasible(total) && (k <= 3L || total <= 2 * m || any(
      budgets$status == "feasible" & budgets$sampling == "exact"))
    if (exact) {
      f <- run_fit(total, NA_integer_, "exact", previous[[1L]], exact = TRUE)
      return(list(status = if (f$status == "converged") "exact" else "unresolved",
                  center = if (f$status == "converged") f$effects, size = total,
                  agreement = if (f$status == "converged") 0 else NA_real_,
                  history = c(history, list(data.frame(size = total, replication = "exact",
                                                      status = f$status, seconds = f$seconds)))))
    }
    if (!feasible(m)) {
      return(list(status = "storage_unresolved", center = NULL, size = m,
                  agreement = NA_real_, history = history))
    }
    refs <- lapply(1:2, function(j) {
      run_fit(m, case$seed + 100000L * k + 10L * as.integer(log2(m)) + j,
              paste("reference", m, j, sep = "-"), previous[[j]])
    })
    good <- vapply(refs, function(f) f$status == "converged", logical(1))
    gap <- if (all(good)) max(abs(refs[[1L]]$effects - refs[[2L]]$effects)) else NA_real_
    history[[length(history) + 1L]] <- data.frame(
      size = m, replication = 1:2, status = vapply(refs, `[[`, character(1L), "status"),
      seconds = vapply(refs, `[[`, numeric(1L), "seconds"), agreement = gap)
    if (all(good) && gap <= reference_tolerance) {
      return(list(status = "approximate", center = (refs[[1L]]$effects + refs[[2L]]$effects) / 2,
                  size = m, agreement = gap, history = history))
    }
    if (any(vapply(refs, function(f) f$status == "error", logical(1)))) {
      return(list(status = "fit_error", center = NULL, size = m, agreement = gap, history = history))
    }
    previous <- lapply(refs, function(f) if (f$status == "converged") f$engine)
    m <- 2 * m
  }
}

ref <- if (any(budgets$status == "feasible")) reference() else
  list(status = "no_feasible_candidate", center = NULL, size = NA_real_,
       agreement = NA_real_, history = list())
if (length(ref$history)) {
  ref$history <- do.call(rbind, lapply(ref$history, function(h) {
    if (!"agreement" %in% names(h)) h$agreement <- ref$agreement
    h
  }))
} else ref$history <- data.frame()
fits <- list()
if (!is.null(ref$center)) {
  actual <- sort(unique(budgets$budget[budgets$status == "feasible"]))
  for (j in seq_len(5L)) {
    warm <- NULL
    for (m in actual) {
      exact <- m == total
      if (exact && j > 1L) next
      tag <- if (exact) "exact" else paste("fit", format(m, scientific = FALSE, trim = TRUE), j, sep = "-")
      f <- run_fit(m, case$seed + 200000L * k + j, tag, warm, exact)
      if (f$status == "converged") warm <- f$engine
      error <- if (length(f$effects)) abs(f$effects - ref$center) else rep(NA_real_, nrow(contrasts$grid))
      position <- contrasts$grid$effect == "position"
      spread <- contrasts$grid$effect != "position"
      pass <- function(rows) f$status == "converged" && max(error[rows]) <= tol
      fits[[length(fits) + 1L]] <- data.frame(
        budget = m, repetition = if (exact) 0L else j, exact, status = f$status,
        passed = pass(TRUE), position_pass = pass(position), spread_pass = pass(spread),
        max_error = max(error), position_max = max(error[position]), spread_max = max(error[spread]),
        transform_RMSE = sqrt(mean(error^2)), position_RMSE = sqrt(mean(error[position]^2)),
        spread_RMSE = sqrt(mean(error[spread]^2)), fit_seconds = f$seconds,
        D2 = f$D2, RMSE = f$RMSE, warnings = f$warnings, error = f$error
      )
    }
  }
}
save_checkpoint(list(case = case, budgets = budgets, reference = ref[c("status", "size", "agreement", "history")],
                     fits = do.call(rbind, fits)), out)
