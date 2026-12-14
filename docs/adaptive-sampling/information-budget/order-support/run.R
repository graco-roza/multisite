# Rscript run.R CHECKPOINTS development|validation|empirical pilot|CONDITION
library(multisite)
root <- "docs/adaptive-sampling/information-budget"
source(file.path(root, "simultaneous", "design.R"))
ms <- asNamespace("multisite")
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
store <- args[1L]
cohort <- args[2L]
stage <- args[3L]
dir.create(store, recursive = TRUE, showWarnings = FALSE)
if (cohort == "empirical") stopifnot(file.exists(file.path(store, "simulation-calibration.rds")))

targets <- expand.grid(support = c(.90, .95, .99), error = c("maximum", "rms"))
targets$target <- "supported"
targets <- rbind(data.frame(support = NA_real_, error = c("maximum", "maximum", "rms"),
                            target = c("full", "prediction", "prediction")), targets)
targets$key <- ifelse(is.na(targets$support), paste(targets$target, targets$error, sep = "-"),
                      paste(targets$target, targets$support, targets$error, sep = "-"))
if (cohort == "empirical") {
  frozen <- readRDS(file.path(store, "simulation-calibration.rds"))
  targets <- subset(targets, target != "supported" | key == frozen$key)
}
grid <- if (cohort == "empirical") readRDS(file.path(store, "empirical-cases.rds")) else {
  subset(campaign_grid(cohort), replicate <= 2L & scenario %in% c("S01", "S04", "S06", "S11"))
}
get_case <- function(i) {
  case <- grid[i, ]
  sim <- if (cohort == "empirical") readRDS(case$data_path) else {
    simulate_simultaneous(case, case$seed)
  }
  if (is.null(sim$type)) sim$type <- "abundance"
  if (!is.null(sim$coordinates)) sim$distance <- coords_dist(as.matrix(sim$coordinates), lonlat = TRUE)
  list(case = case, sim = sim)
}
cache <- function(path, expr) {
  if (file.exists(path)) return(readRDS(path))
  val <- force(expr)
  tmp <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(tmp))
  saveRDS(val, tmp)
  stopifnot(file.rename(tmp, path))
  val
}
tag <- function(case, d) cbind(case[rep(1L, nrow(d)), , drop = FALSE], d)
pilot <- function(case, sim) {
  seed <- case$seed + 5000L * case$order
  budgets <- lapply(seq_len(nrow(targets)), function(j) {
    t <- targets[j, ]
    info <- msgdum_information(sim$community, sim$environment, order = case$order,
      type = sim$type, coordinates = sim$coordinates, geographic = !is.null(sim$distance),
      lonlat = !is.null(sim$distance), exact_limit = 0, target = t$target, error = t$error,
      method = "gaussian", support = if (is.na(t$support)) .95 else t$support, seed = seed)
    stopifnot(all(info$summary$model_fits == 0L))
    info
  })
  names(budgets) <- targets$key
  idx <- withr::with_seed(case$seed + 14000L * case$order,
    ms$uniform_model_sets_cpp(nrow(sim$community), case$order, 8192L))
  raw <- ms$.coverage_space(as.matrix(sim$environment), idx, sim$distance, geo_scale = c(0, 1))
  list(case = case, values = budgets, audit_space = as.data.frame(raw[seq(1, nrow(raw), by = 16L), ]))
}
case_pilot <- function(d) {
  cache(file.path(store, paste0(d$case$id, "-pilot.rds")), pilot(d$case, d$sim))
}

if (stage == "pilot") {
  for (i in seq_len(nrow(grid))) {
    d <- get_case(i)
    p <- case_pilot(d)
    message(d$case$id, " ", paste(vapply(p$values, function(x) x$summary$recommended_sets,
                                        numeric(1L)), collapse = " "))
  }
  quit(save = "no")
}

i <- match(stage, grid$id)
stopifnot(!is.na(i))
d <- get_case(i)
case <- d$case
sim <- d$sim
k <- case$order
n <- nrow(sim$community)
population <- round(choose(n, k))
p <- case_pilot(d)
budgets <- do.call(rbind, Map(function(info, key) {
  s <- info$summary
  s$key <- key
  s$budget <- pmin(population, s$recommended_sets)
  s
}, p$values, names(p$values)))

draw <- function(m, seed) withr::with_seed(seed, ms$uniform_model_sets_cpp(n, k, as.integer(m)))
initial <- matrix(seq_len(k), nrow = 1L)
env <- sim$environment
base <- msgdum_design(env, initial, sim$distance,
                      dist_range = if (!is.null(sim$distance)) ms$.pair_distance_range(sim$distance))
template <- msgdum_position_design(base, env, "linear")
compact <- ms$.gdum_compact_design(template, base, env, sim$distance, initial)
design_for <- function(idx) msgdum_position_design(
  msgdum_design(env, idx, sim$distance, ref = base), env, "linear"
)
response_for <- function(idx) {
  r <- ms$.gdum_group_response(sim$community, idx,
                               if (sim$type == "abundance") "relative" else "total")
  stopifnot(all(r$keep))
  r
}
audit <- design_for(draw(8192L, case$seed + 14000L * k))
audit_x <- ms$.position_layout(audit, TRUE)$X
raw <- ms$.information_support_space(audit, env, sim$distance)
full <- ms$.information_contrasts(template, 101L)
working <- p$values[["prediction-maximum"]]$pilots$response_mean[1L]
tolerance <- .05
fits_dir <- file.path(store, "fits", case$id)
dir.create(fits_dir, recursive = TRUE, showWarnings = FALSE)

# The group matrix and response, trial and model-weight vectors must fit.
physical_memory <- if (file.exists("/proc/meminfo")) {
  text <- grep("^MemTotal:", readLines("/proc/meminfo"), value = TRUE)
  as.numeric(strsplit(trimws(text), "[[:space:]]+")[[1L]][2L]) * 1024
} else {
  as.numeric(system2("sysctl", c("-n", "hw.memsize"), stdout = TRUE, stderr = FALSE)[1L])
}
feasible <- function(m) is.finite(m) && m <= .Machine$integer.max %/% k &&
  (!is.finite(physical_memory) || m * (4 * k + 32) <= physical_memory)

fit <- function(m, seed, label, start = NULL, exact = FALSE) {
  path <- file.path(fits_dir, paste0(label, ".rds"))
  cache(path, {
    t <- system.time(value <- tryCatch({
      idx <- if (exact) ms$coverage_enumerate_cpp(n, k, m) else draw(m, seed)
      compact$idx <- idx
      r <- response_for(idx)
      e <- ms$.gdum_stream_fit(compact, r$y, r$trials, NULL, ridge = 0, start = start,
                               assessment = FALSE)
      stopifnot(all(e$strengths == 0))
      list(engine = e, status = if (e$converged && !e$constant) "converged" else "unresolved")
    }, error = function(e) list(status = "fit_error", detail = conditionMessage(e))))[["elapsed"]]
    message(case$id, " ", label, " ", value$status, " ", round(t, 2), " s")
    value$seconds <- unname(t)
    value
  })
}
get_reference <- function() {
  size <- 32768
  previous <- list(NULL, NULL)
  repeat {
    if (feasible(population) && (k <= 3L || population <= 2 * size)) {
      f <- fit(population, NA_integer_, "exact", previous[[1L]], exact = TRUE)
      return(list(fit = f, gap = 0, budget = population, kind = "exact"))
    }
    if (!feasible(size)) return(list(fit = list(status = "storage_unresolved"),
                                     gap = NA_real_, budget = size, kind = "unresolved"))
    f <- lapply(1:2, function(j) fit(size, case$seed + 99000L * k + 100L * as.integer(log2(size)) + j,
                                  paste("reference", size, j, sep = "-"), previous[[j]]))
    status <- vapply(f, `[[`, character(1L), "status")
    if (any(status == "fit_error")) return(list(fit = f[[which(status == "fit_error")[1L]]],
                                               gap = NA_real_, budget = size, kind = "unresolved"))
    if (all(status == "converged")) {
      a <- f[[1L]]$engine$coef
      b <- f[[2L]]$engine$coef
      gap <- max(abs(full$matrix %*% (a - b)),
                 abs(plogis(audit_x %*% a) - plogis(audit_x %*% b)))
      message(case$id, " reference agreement ", format(gap, digits = 4))
      if (gap <= .01) {
        f[[1L]]$engine$coef <- (a + b) / 2
        return(list(fit = f[[1L]], gap = gap, budget = size, kind = "stable independent pair"))
      }
      previous <- lapply(f, `[[`, "engine")
    }
    size <- 2 * size
  }
}

# Audit the pilot's intervals on independent combinations. Effects are built
# from these rows while retaining the pilot's exact interval endpoints.
audit_curves <- function(intervals, rms) {
  l <- ms$.position_layout(audit, TRUE)
  lapply(seq_len(nrow(intervals)), function(j) {
    s <- intervals[j, ]
    v <- match(s$predictor, audit$vars)
    x <- if (s$effect == "geographic") raw[, ncol(raw)] else
      raw[, 2L * v - as.integer(s$effect == "position")]
    inside <- x >= s$lower & x <= s$upper
    interval <- c(s$lower, s$upper)
    evaluated <- if (rms && any(inside)) sort(x[inside]) else seq(s$lower, s$upper, length.out = 101)
    out <- x[!inside]
    grid <- c(s$lower, evaluated, out)
    B <- if (s$effect == "position") {
      columns <- l$pos[v]
      matrix(grid / audit$basis$scale[v], ncol = 1L)
    } else if (s$effect == "geographic") {
      columns <- tail(l$dir, 3L)
      z <- (grid - audit$dist_range[1L]) / max(diff(audit$dist_range), 1e-12)
      predict(audit$dist_basis, pmax(0, pmin(1, z)))[, 1:3, drop = FALSE]
    } else {
      columns <- l$dir[3L * (v - 1L) + 1:3]
      # Compute the supported curve on the independent audit sample. Its
      # exterior is a separate conditional summary anchored to the same point.
      supported <- ms$.information_spread_summary(x, audit_x[, columns, drop = FALSE],
                                                   c(s$lower, evaluated), interval, bins = 101L)
      exterior <- if (length(out)) ms$.information_spread_summary(
        x, audit_x[, columns, drop = FALSE], out, range(x), bins = 101L)
      rbind(supported, exterior)
    }
    list(B = sweep(B, 2L, B[1L, ], "-"), columns = columns, effect = s$effect,
         inside = seq_along(grid) <= length(evaluated) + 1L, audit_mass = mean(inside))
  })
}
support_curves <- lapply(p$values, function(x) {
  if (!is.null(x$support) && nrow(x$support)) audit_curves(x$support, x$summary$error == "rms")
})
mass <- do.call(rbind, lapply(seq_along(support_curves), function(j) {
  b <- support_curves[[j]]
  if (!length(b)) return(NULL)
  cbind(p$values[[j]]$support, key = names(support_curves)[j],
        realised_mass = vapply(b, `[[`, numeric(1L), "audit_mass"))
}))
ref <- get_reference()
results <- list()
prediction_checks <- list()
if (ref$fit$status == "converged") {
  beta <- ref$fit$engine$coef
  pred_ref <- drop(plogis(audit_x %*% beta))
  valid <- vapply(budgets$budget, feasible, logical(1))
  candidates <- sort(unique(c(min(population, 4096), budgets$budget[valid])))
  path_seeds <- case$seed + 160000L * k + seq_len(5L)
  for (j in seq_along(path_seeds)) {
    previous <- NULL
    for (m in candidates) {
      exact <- m == population
      if (exact && j > 1L) next
      f <- fit(m, path_seeds[j], if (exact) "exact" else paste("fit", m, j, sep = "-"),
               previous, exact)
      if (f$status == "converged") previous <- f$engine
      delta <- if (f$status == "converged") f$engine$coef - beta else rep(NA_real_, length(beta))
      full_error <- abs(drop(full$matrix %*% delta))
      linear <- drop(audit_x %*% delta)
      actual <- drop(plogis(audit_x %*% (beta + delta))) - pred_ref
      approximate <- working * (1 - working) * linear
      local_derivative <- pred_ref * (1 - pred_ref) * linear
      for (saturated in c(FALSE, TRUE)) {
        rows <- (pred_ref >= .95 | pred_ref <= .05) == saturated
        if (!any(rows)) next
        prediction_checks[[length(prediction_checks) + 1L]] <- data.frame(
          budget = m, repetition = if (exact) 0L else j, exact, saturated, n = sum(rows),
          actual_RMSE = sqrt(mean(actual[rows]^2)), actual_max = max(abs(actual[rows])),
          working_delta_RMSE = sqrt(mean((approximate[rows] - actual[rows])^2)),
          local_delta_RMSE = sqrt(mean((local_derivative[rows] - actual[rows])^2)))
      }
      for (row in seq_len(nrow(budgets))) {
        a <- budgets[row, ]
        b <- support_curves[[a$key]]
        measure <- if (a$error == "rms") function(x) sqrt(mean(x^2)) else function(x) max(abs(x))
        outside <- NA_real_
        by_effect <- c(position = NA_real_, spread = NA_real_)
        error <- if (a$target == "full") measure(full_error) else if (a$target == "prediction") {
          measure(actual)
        } else {
          distances <- lapply(b, function(z) drop(z$B %*% delta[z$columns]))
          inner <- mapply(function(e, z) measure(e[z$inside]), distances, b)
          outer <- mapply(function(e, z) if (any(!z$inside)) max(abs(e[!z$inside])) else
            NA_real_, distances, b)
          if (any(is.finite(outer))) outside <- max(outer, na.rm = TRUE)
          effect <- vapply(b, `[[`, character(1L), "effect")
          by_effect["position"] <- max(inner[effect == "position"])
          by_effect["spread"] <- max(inner[effect != "position"])
          max(inner)
        }
        results[[length(results) + 1L]] <- data.frame(key = a$key, budget = m,
          recommended = a$budget, repetition = if (exact) 0L else j, exact,
          status = f$status, error, pass = is.finite(error) && error <= tolerance,
          supported_position_error = by_effect[["position"]],
          supported_spread_error = by_effect[["spread"]], outside_max = outside,
          full_max = max(full_error), full_rmse = sqrt(mean(full_error^2)),
          prediction_RMSE = sqrt(mean(actual^2)), prediction_max = max(abs(actual)),
          fit_seconds = f$seconds)
      }
    }
  }
}

file <- file.path(store, paste0(case$id, "-result.rds"))
invisible(cache(file, list(case = case, budget = budgets, mass = mass,
                 raw = as.data.frame(raw), reference = ref[c("gap", "budget", "kind")],
                 reference_status = ref$fit$status,
                 results = do.call(rbind, results), prediction_checks = do.call(rbind, prediction_checks))))
invisible(NULL)
