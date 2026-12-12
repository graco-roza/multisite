# Rscript docs/predictive-benchmark/simulated-sampling-budget.R OUTPUT_DIR [REPLICATES] [ridge|sparse-extension]
args <- commandArgs(TRUE)
out <- args[1L]
reps <- if (length(args) > 1L) as.integer(args[2L]) else 12L
ridge_diagnostic <- length(args) > 2L && identical(args[3L], "ridge")
sparse_extension <- length(args) > 2L && identical(args[3L], "sparse-extension")
stopifnot(length(out) == 1L, !is.na(out), reps >= 1L)
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Load the existing manuscript's generators without attaching their historical
# package or running their original analyses.
generator <- new.env()
for (statement in parse("docs/final_gdum/design.R")) {
  if (is.call(statement) && identical(statement[[1L]], as.name("<-")) &&
      as.character(statement[[2L]]) %in% c("mechanisms", "scenario_id", "environment", "sites")) {
    eval(statement, generator)
  }
}
budgets <- as.integer(2^(if (sparse_extension) 13:18 else 9:16))
k <- 3L
reference_budget <- 2^17
rms <- function(x) sqrt(mean(x^2))
# macOS optionally accelerates the same exact search with Apple's BLAS.
# The package's exact nearest-neighbour search is the portable fallback.
fast_nearest <- NULL
if (Sys.info()[["sysname"]] == "Darwin" && Sys.getenv("SAMPLING_SIM_ACCELERATE") == "1") {
  fast_nearest <- withr::with_envvar(c(PKG_LIBS = "-framework Accelerate"), {
    native <- new.env()
    Rcpp::sourceCpp("docs/predictive-benchmark/simulated-sampling-nearest.cpp", env = native)
    native$sampling_nearest_blas
  })
}
accelerated <- function(points, queries) {
  !is.null(fast_nearest) && ncol(points) >= 16L && nrow(points) >= 2048L &&
    nrow(queries) >= 128L
}
nearest <- function(points, queries) {
  if (accelerated(points, queries)) return(fast_nearest(points, queries)$distance / sqrt(ncol(points)))
  multisite:::.coverage_nearest(points, queries)
}
select_target <- function(candidates, sampled, reference, distance, size) {
  gaps <- utils::head(order(distance, decreasing = TRUE), size)
  if (is.null(sampled) || !accelerated(candidates, reference[gaps, , drop = FALSE])) {
    return(multisite:::.coverage_target_rows(candidates, sampled, reference, distance, size))
  }
  matches <- fast_nearest(candidates, reference[gaps, , drop = FALSE])$index
  primary <- unique(matches)
  if (length(primary) == size) return(primary)
  closest <- nearest(sampled, candidates)
  utils::head(c(primary, setdiff(order(closest, decreasing = TRUE), primary)), size)
}
draw <- function(n, m, seed) withr::with_seed(seed, {
  multisite:::coverage_draw_cpp(multisite:::coverage_sampler_cpp(n, k, lchoose(n, k)), m)
})

# Continue one nested path with the package's existing space-filling selector,
# candidate buffer and doubling grid. Its selected sets have no proposal
# weights, so this is a comparison of the experimental unweighted fit.
space_filling <- function(z, n, targeting, seed) withr::with_seed(seed, {
  sampler <- multisite:::coverage_sampler_cpp(n, k, lchoose(n, k))
  chosen <- unused <- matrix(integer(), 0L, k)
  selected <- NULL
  best <- rep(Inf, nrow(targeting))
  for (m in budgets) {
    add <- m - nrow(chosen)
    more <- 2L * add + 256L - nrow(unused)
    unused <- rbind(unused, multisite:::coverage_draw_cpp(sampler, more))
    features <- multisite:::.coverage_space(z, unused)
    take <- select_target(features, selected, targeting, best, add)
    new <- features[take, , drop = FALSE]
    chosen <- rbind(chosen, unused[take, , drop = FALSE])
    unused <- unused[-take, , drop = FALSE]
    selected <- rbind(selected, new)
    best <- pmin(best, nearest(new, targeting))
  }
  chosen
})

run_one <- function(scenario, replicate) {
  known <- startsWith(scenario, "known")
  seed <- 84013L + 4051L * replicate + 100000L * match(scenario, scenarios)
  scenario_data <- switch(scenario, known_independent = "occurrence", known_correlated = "correlated",
                          community_contrasting = "contrasting", community_correlated = "correlated",
                          community_sparse = "contrasting")
  n <- switch(scenario, known_independent = 250L, known_correlated = 1077L, 150L)
  env <- generator$environment(n, scenario_data, seed)
  if (known) env <- withr::with_seed(seed + 11L, {
    nuisance <- replicate(17L, 2 * stats::pnorm(rnorm(n)) - 1)
    if (scenario == "known_correlated") {
      nuisance[, 1:4] <- .75 * as.numeric(scale(env$phosphorus)) + .66 * nuisance[, 1:4]
    }
    cbind(env, setNames(as.data.frame(nuisance), paste0("noise", 1:17)))
  })
  community <- function(seed) {
    counts <- generator$sites(env, scenario_data, seed)
    if (scenario != "community_sparse") return(counts)
    # A low-sharing stress case from the contrasting-niche generator. Remove
    # its universal taxon, thin occupancy and keep all simulated sites nonempty.
    original <- counts[, -1L, drop = FALSE]
    counts <- original * matrix(stats::runif(length(original)) < .25, nrow(original))
    for (i in which(rowSums(counts) == 0)) {
      if (sum(original[i, ]) > 0) {
        counts[i, sample.int(ncol(original), 1L, prob = original[i, ])] <- 1
      } else {
        optimum <- seq(.03, .97, length.out = ncol(original))
        counts[i, which.min(abs((env$phosphorus[i] - 10) / 75 - optimum))] <- 1
      }
    }
    counts
  }
  x <- if (!known) community(seed + 991L)
  z <- multisite:::.coverage_scaling(env)$environment
  basis <- multisite::msgdum_design(env, cbind(seq_len(n-1L), 2:n))
  build <- function(idx) multisite::msgdum_position_design(
    multisite::msgdum_design(env, idx, ref = basis), env, "nonlinear")
  audit <- draw(n, 3000L, seed + 1L)
  targeting <- multisite:::.coverage_space(z, draw(n, 3000L, seed + 2L))
  audit_space <- multisite:::.coverage_space(z, audit)
  audit_layout <- multisite:::.position_layout(build(audit), FALSE)
  X <- audit_layout$X
  groups <- audit_layout[c("pos", "dir")]
  beta <- setNames(rep(0, ncol(X)), colnames(X))
  active <- c(groups$dir[1:6], groups$pos[1:6])
  beta[1L] <- -.78
  beta[groups$dir[1:6]] <- c(.3, .65, 1.65, .10, .20, .35)
  beta[groups$pos[1:6]] <- c(.28, -.95, .70, .12, -.18, .07)
  latent <- withr::with_seed(seed + 3L, rnorm(n, sd = .28))
  response <- function(idx, design) {
    if (!known) return(multisite::msgdum_response(x, idx, "relative")$y)
    X <- multisite:::.position_layout(design, FALSE)$X
    stats::plogis(drop(X %*% beta) + rowMeans(matrix(latent[idx], nrow(idx))))
  }
  if (known) {
    # Integrate the shared site shock over repeated communities. This preserves
    # the exact latent generating coefficients and supplies the marginal mean.
    eta <- drop(X %*% beta)
    nodes <- stats::qnorm(((1:101) - .5) / 101, sd = .28 / sqrt(k))
    target_y <- rowMeans(stats::plogis(outer(eta, nodes, "+")))
  } else {
    # The niche generator has true conditional dissimilarities, but no true
    # MS-GDUM coefficients. Average independent communities at the same sites.
    target_y <- numeric(nrow(audit))
    for (j in seq_len(256L)) {
      counts <- community(seed + 1500L + j)
      target_y <- target_y + multisite::msgdum_response(counts, audit, "relative")$y
    }
    target_y <- target_y / 256
  }
  fit <- function(idx, weights = NULL) {
    design <- build(idx)
    multisite::msgdum_fit_position(design, response(idx, design),
                                   sampling_weights = weights, ridge = .001)
  }
  reference_sets <- if (sparse_extension) {
    multisite:::coverage_enumerate_cpp(n, k, choose(n, k))
  } else draw(n, reference_budget, seed + 4L)
  if (ridge_diagnostic) {
    settings <- expand.grid(realized_site_noise = c(FALSE, TRUE), ridge = c(0, .001))
    truth <- stats::plogis(drop(X %*% beta))
    return(do.call(rbind, lapply(c(8192L, 32768L, reference_budget), function(m) {
      idx <- reference_sets[seq_len(m), , drop = FALSE]
      design <- build(idx)
      X_ref <- multisite:::.position_layout(design, FALSE)$X
      conditional <- stats::plogis(drop(X_ref %*% beta))
      observed <- response(idx, design)
      do.call(rbind, lapply(seq_len(nrow(settings)), function(i) {
        setting <- settings[i, ]
        y <- if (setting$realized_site_noise) observed else conditional
        model <- multisite::msgdum_fit_position(design, y, ridge = setting$ridge)
        p <- stats::plogis(drop(X %*% model$coef))
        cbind(data.frame(scenario, replicate, budget = m), setting, converged = model$converged,
          active_coefficient_truth_rmse = rms(model$coef[active] - beta[active]),
          conditional_prediction_rmse = rms(p - truth))
      }))
    })))
  }
  ref <- fit(reference_sets)
  target_p <- stats::plogis(drop(X %*% ref$coef))
  centered <- function(a) a - mean(a)
  evaluate <- function(idx, w, method, m) {
    started <- proc.time()[["elapsed"]]
    model <- fit(idx, w)
    b <- model$coef
    effect_loss <- function(group, target) centered(drop(X[, groups[[group]], drop = FALSE] %*%
      (b[groups[[group]]] - target[groups[[group]]])))
    coef_loss <- function(group, target) rms(b[groups[[group]]] - target[groups[[group]]])
    p <- stats::plogis(drop(X %*% b))
    data.frame(scenario, replicate, method, budget = m,
      converged = model$converged, reference_converged = ref$converged,
      truth_pred_rmse = rms(p - target_y), ref_truth_pred_rmse = rms(target_p - target_y),
      ref_pred_rmse = rms(p - target_p),
      position_truth_rmse = if (known) rms(effect_loss("pos", beta)) else NA_real_,
      spread_truth_rmse = if (known) rms(effect_loss("dir", beta)) else NA_real_,
      position_coefficient_truth_rmse = if (known) coef_loss("pos", beta) else NA_real_,
      spread_coefficient_truth_rmse = if (known) coef_loss("dir", beta) else NA_real_,
      position_ref_rmse = rms(effect_loss("pos", ref$coef)),
      spread_ref_rmse = rms(effect_loss("dir", ref$coef)),
      active_coefficient_truth_rmse = if (known) rms(b[active] - beta[active]) else NA_real_,
      ref_active_coefficient_truth_rmse = if (known) rms(ref$coef[active] - beta[active]) else NA_real_,
      active_coefficient_ref_rmse = if (known) rms(b[active] - ref$coef[active]) else NA_real_,
      position_coefficient_ref_rmse = coef_loss("pos", ref$coef),
      spread_coefficient_ref_rmse = coef_loss("dir", ref$coef),
      ref_position_coefficient_truth_rmse = if (known) rms(ref$coef[groups$pos] - beta[groups$pos]) else NA_real_,
      ref_spread_coefficient_truth_rmse = if (known) rms(ref$coef[groups$dir] - beta[groups$dir]) else NA_real_,
      coverage = mean(nearest(multisite:::.coverage_space(z, idx), audit_space) <= .25),
      shared = if (!known) mean(multisite::msgdum_response(x, idx, "relative")$y < 1) else NA_real_,
      ess = if (is.null(w)) nrow(idx) else sum(w)^2 / sum(w^2), seconds = proc.time()[["elapsed"]] - started)
  }
  max_budget <- max(budgets)
  pools <- list(uniform = list(idx = draw(n, max_budget, seed + 5L)))
  if (!sparse_extension) pools$space_filling <- list(
    idx = space_filling(z, n, targeting, seed + 6L))
  if (!known) {
    pools$species <- multisite::sample_sets_species(x, k, max_budget, seed = seed + 7L)
    if (!sparse_extension) pools$environmental <- withr::with_seed(seed + 8L, {
      strata <- stats::kmeans(z, centers = 6L, nstart = 5L)$cluster
      list(idx = multisite::sample_sets_balanced(n, k, max_budget, design = "environment", strata = strata))
    })
  }
  rows <- lapply(names(pools), function(method) {
    proposal <- pools[[method]]
    do.call(rbind, lapply(budgets, function(m) {
      use <- seq_len(m)
      evaluate(proposal$idx[use, , drop = FALSE], proposal$sampling_weights[use], method, m)
    }))
  })
  do.call(rbind, rows)
}

scenarios <- c("known_independent", "known_correlated", "community_contrasting",
               "community_correlated", "community_sparse")
selected <- Sys.getenv("SAMPLING_SIM_CASES")
selected <- if (nzchar(selected)) strsplit(selected, ",", fixed = TRUE)[[1L]] else scenarios
stopifnot(all(selected %in% scenarios))
if (ridge_diagnostic) selected <- intersect(selected, scenarios[1:2])
if (sparse_extension) selected <- "community_sparse"
jobs <- expand.grid(scenario = selected, replicate = seq_len(reps), stringsAsFactors = FALSE)
run_job <- function(i) {
  scenario <- jobs$scenario[i]
  replicate <- jobs$replicate[i]
  path <- file.path(out, sprintf("%s-%02d.csv", scenario, replicate))
  if (!file.exists(path)) {
    message(scenario, " replicate ", replicate, " started")
    x <- run_one(scenario, replicate)
    utils::write.csv(x, paste0(path, ".tmp"), row.names = FALSE)
    stopifnot(file.rename(paste0(path, ".tmp"), path))
    message(scenario, " replicate ", replicate, " finished")
  }
  utils::read.csv(path)
}
cores <- as.integer(Sys.getenv("SAMPLING_SIM_CORES", "1"))
runs <- if (cores > 1L && .Platform$OS.type != "windows") {
  parallel::mclapply(seq_len(nrow(jobs)), run_job, mc.cores = cores, mc.preschedule = FALSE)
} else lapply(seq_len(nrow(jobs)), run_job)
stopifnot(all(vapply(runs, is.data.frame, TRUE)))
name <- if (ridge_diagnostic) "ridge-diagnostic.csv" else "simulation-results.csv"
utils::write.csv(do.call(rbind, runs), file.path(out, name), row.names = FALSE)
