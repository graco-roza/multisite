#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(multisite))
options(warn = 1, multisite.coverage.progress = TRUE)
for (file in c("data.R", "coverage.R", "models.R")) source(file.path("docs/predictive-benchmark", file))

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 3L)
name <- args[[1L]]
out <- normalizePath(args[[2L]], mustWork = FALSE)
k <- as.integer(args[[3L]])
repeats <- if (length(args) >= 4L) as.integer(args[[4L]]) else 30L
workers <- if (length(args) >= 5L) as.integer(args[[5L]]) else 1L
sampling_cores <- if (length(args) >= 6L) as.integer(args[[6L]]) else 1L
dir.create(out, recursive = TRUE, showWarnings = FALSE)
data <- benchmark_data(name, out)
data$dist <- if (!is.null(data$coordinates)) coords_dist(as.matrix(data$coordinates), lonlat = TRUE)
parts <- make_splits(nrow(data$community), repeats)
if (k > min(length(parts[[1L]]$train) - 4L, length(parts[[1L]]$validation))) {
  stop("Order ", k, " cannot be evaluated with this site's 70:30 split")
}
atomic_save <- function(object, path, compress) {
  tmp <- paste0(path, ".", Sys.getpid(), ".tmp")
  saveRDS(object, tmp, compress = compress)
  if (!file.rename(tmp, path)) stop("Unable to publish completed checkpoint ", path)
}

manifest <- file.path(out, paste0(name, "-manifest.rds"))
if (!file.exists(manifest)) {
  atomic_save(list(dataset = name, shape = dim(data$community), predictors = names(data$environment),
    sites = rownames(data$community), parts = parts, session = utils::sessionInfo()), manifest, TRUE)
} else {
  previous <- readRDS(manifest)
  stopifnot(identical(parts, previous$parts), identical(rownames(data$community), previous$sites))
}
native_only <- identical(Sys.getenv("BENCHMARK_STAGE"), "native")
sample_partition <- Sys.getenv("BENCHMARK_SAMPLE_PARTITION")
stopifnot(sample_partition %in% c("", "train", "validation"))
selected_splits <- Sys.getenv("BENCHMARK_SPLITS")
selected_splits <- if (nzchar(selected_splits)) {
  as.integer(strsplit(selected_splits, ",", fixed = TRUE)[[1L]])
} else seq_along(parts)
stopifnot(length(selected_splits) > 0L, all(selected_splits %in% seq_along(parts)))

one <- function(i) {
  path <- file.path(out, sprintf("%s-k%d-s%02d.rds", name, k, i))
  native_path <- sub("[.]rds$", "-native.rds", path)
  if (file.exists(path) || (native_only && file.exists(native_path))) return(invisible(NULL))
  set.seed(41700L + i + 900L * k)
  seeds <- sample.int(100000000L, 10)
  part <- parts[[i]]
  stopifnot(!length(intersect(part$train, part$validation)))
  recipe <- make_recipe(data$environment, part$train)
  started <- proc.time()[["elapsed"]]
  message(name, " order ", k, " split ", i, " sampling")

  get_sample <- function(sites, seed, label) {
    env <- recipe$values[sites, , drop = FALSE]
    xy <- if (!is.null(data$coordinates)) data$coordinates[sites, , drop = FALSE]
    cache <- sub("[.]rds$", paste0("-", label, ".rds"), path)
    if (file.exists(cache)) return(readRDS(cache))
    t0 <- proc.time()[["elapsed"]]
    if (k == 2L) {
      saved <- list(sets = random_groups(nrow(env), k, Inf, seed),
                    sampling = exact_pair_record(nrow(env)))
    } else {
      pilot_cache <- file.path(out, sprintf("%s-k%d-%s-pilot-budget.rds", name, k, label))
      pilot <- if (i > 1L && file.exists(pilot_cache)) readRDS(pilot_cache)
      if (!is.null(pilot) && pilot$split >= i) pilot <- NULL
      if (is.null(pilot) && i > 1L) {
        # The first passing split is the pilot. Inspect backup splits only
        # after each preceding candidate has a saved independent audit.
        for (candidate in seq_len(min(3L, i - 1L))) {
          pilot_checkpoint <- file.path(out, sprintf("%s-k%d-s%02d-%s.rds", name, k, candidate, label))
          if (!file.exists(pilot_checkpoint)) break
          previous <- readRDS(pilot_checkpoint)$sampling
          if (NROW(previous$selection) == 30L && isTRUE(previous$summary$fresh_audit >= .95) &&
              isTRUE(previous$summary$site_coverage == 1)) {
            pilot <- list(split = candidate, summary = previous$summary)
            atomic_save(pilot, pilot_cache, FALSE)
            break
          }
        }
      }
      if (!is.null(pilot)) {
        reuse_seed <- withr::with_seed(seed, sample.int(.Machine$integer.max, 1L))
        saved <- audit_pilot_budget(env, xy, k, reuse_seed, pilot)
        if (!is.null(saved$rejected_audit)) {
          message(label, ": pilot budget audit = ", round(saved$rejected_audit, 4),
                  ", site coverage = ", round(saved$rejected_site_coverage, 4),
                  "; using uncapped adaptive sampling")
        } else {
          message(label, ": reused pilot budget of ", nrow(saved$sets),
                  " groups; audit = ", round(saved$sampling$summary$fresh_audit, 4))
        }
      } else {
        saved <- NULL
      }
      if (is.null(saved$sets)) {
        result <- get_sampling(env, xy, k, seed, sampling_cores)
        sampling <- sampling_record(result)
        if (!is.null(saved$rejected_audit)) {
          sampling$budget_source <- "adaptive_fallback"
          sampling$pilot_split <- pilot$split
          sampling$pilot_budget <- pilot$summary$combinations
          sampling$pilot_rejected_audit <- saved$rejected_audit
          sampling$pilot_rejected_site_coverage <- saved$rejected_site_coverage
        }
        saved <- list(sets = result$results[[1L]]$fresh_sets, sampling = sampling)
      }
    }
    saved$elapsed <- proc.time()[["elapsed"]] - t0
    atomic_save(saved, cache, FALSE)
    saved
  }
  if (nzchar(sample_partition)) {
    get_sample(part[[sample_partition]], seeds[match(sample_partition, c("train", "validation"))],
               sample_partition)
    return(invisible(NULL))
  }
  design <- list(train = get_sample(part$train, seeds[1], "train"),
                 validation = get_sample(part$validation, seeds[2], "validation"))
  message(name, " order ", k, " split ", i, " fitting, ",
    nrow(design$train$sets), " and ", nrow(design$validation$sets), " groups")
  prepare <- function(sites, design) {
    x <- data$community[sites, , drop = FALSE]
    e <- recipe$values[sites, , drop = FALSE]
    distance <- if (!is.null(data$dist)) data$dist[sites, sites, drop = FALSE]
    sets <- design$sets
    geography <- if (!is.null(distance)) pair_geography(distance, sets)
    list(x = x, e = e, xy = if (!is.null(data$coordinates)) data$coordinates[sites, ],
         d = distance, idx = sets, y = get_response(x, sets, data$type),
         pred = raw_features(e, sets, geography), geo = geography)
  }
  a <- prepare(part$train, design$train)
  b <- prepare(part$validation, design$validation)
  delta <- list()
  curves <- list()
  scores <- list()
  predictions <- list()
  failures <- list()
  tuned <- list()

  record <- function(method, training, validation, converged = NA, component = "total") {
    stopifnot(length(training) == nrow(a$y), length(validation) == nrow(b$y),
      all(is.finite(training)), all(is.finite(validation)))
    ya <- a$y[, component]
    yb <- b$y[, component]
    null <- mean(ya)
    s <- score_predictions(yb, validation, null)
    scores[[paste(method, component)]] <<- data.frame(dataset = name, order = k, split = i,
      model = method, component = component, n_training = length(ya), n_validation = length(yb),
      null = null, in_sample_D2 = score_predictions(ya, training, null)$D2, s,
      converged = converged)
    predictions[[paste(method, component)]] <<- data.frame(model = method,
      component = component, row = seq_along(yb), observed = yb, predicted = validation)
  }
  attempt <- function(method, fun) {
    tryCatch(fun(), error = function(e) {
      msg <- conditionMessage(e)
      message(method, " failed: ", msg)
      failures[[method]] <<- msg
    })
  }
  if (file.exists(native_path)) {
    checkpoint <- readRDS(native_path)
    scores <- checkpoint$score_parts
    predictions <- checkpoint$prediction_parts
    curves <- checkpoint$response_curves
    delta <- checkpoint$importance
    failures <- checkpoint$failures
  } else {
    native <- native_design(a$e, a$idx, a$d)
    validation <- native_design(b$e, b$idx, b$d, native$base)
    for (method in c("MS-GDM", "MS-GDUM")) attempt(method, function() {
      fit <- msgdum_fit_position(native$position, a$y[, "total"], ridge = .001,
                                 spread_only = method == "MS-GDM")
      p <- msgdum_predict(fit, validation$position)
      record(method, msgdum_predict(fit, native$position), p, fit$converged)
      if (i == 1L) {
        curves[[method]] <<- response_curves(b$pred, p)
        layout <- multisite:::.position_layout(validation$position, fit$has_distance)
        X <- if (isTRUE(fit$spread_only)) layout$X[, c(1L, layout$dir), drop = FALSE] else layout$X
        eta <- drop(X %*% fit$coef)
        delta[[method]] <<- withr::with_seed(seeds[8], do.call(rbind, lapply(seq_along(native$base$vars), function(j) {
          ix <- (3L * j - 2L):(3L * j)
          columns <- layout$dir[ix]
          if (!isTRUE(fit$spread_only)) columns <- c(columns, layout$pos[ix])
          contribution <- drop(X[, columns, drop = FALSE] %*% fit$coef[columns])
          permuted <- stats::plogis(eta - contribution + sample(contribution))
          data.frame(feature = native$base$vars[[j]],
            delta_mse = mean((b$y[, "total"] - permuted)^2) - mean((b$y[, "total"] - p)^2))
        })))
      }
    })
    if (name == "epa") {
      attempt("MS-GDUM nutrients", function() {
        cols <- c("TP", "TN", "Chla")
        n <- native_design(a$e[cols], a$idx, a$d)
        v <- native_design(b$e[cols], b$idx, b$d, n$base)
        f <- msgdum_fit_position(n$position, a$y[, "total"], ridge = .001)
        record("MS-GDUM nutrients", msgdum_predict(f, n$position), msgdum_predict(f, v$position), f$converged)
      })
      for (ridge in c(.0001, .01)) {
        label <- paste("MS-GDUM ridge", ridge)
        attempt(label, function() {
          fit <- msgdum_fit_position(native$position, a$y[, "total"], ridge = ridge)
          record(label, msgdum_predict(fit, native$position), msgdum_predict(fit, validation$position),
                 fit$converged)
        })
      }
      attempt("MS-GDUM relaxed spread", function() {
        train <- multisite:::.position_layout(native$position, TRUE)
        test <- multisite:::.position_layout(validation$position, TRUE)
        penalty <- diag(c(0, rep(.001, ncol(train$X) - 1L)))
        f <- multisite:::.position_fit_core(train$X, a$y[, "total"], rep(1, nrow(a$y)),
                                          penalty, nonnegative = integer())
        record("MS-GDUM relaxed spread", plogis(drop(train$X %*% f$coef)),
               plogis(drop(test$X %*% f$coef)), f$converged)
      })
    }

    if (k == 2L) attempt("GDM", function() {
      training <- gdm_table(a$e, a$idx, pair_geography(a$d, a$idx), a$y[, "total"])
      testing <- gdm_table(b$e, b$idx, pair_geography(b$d, b$idx))
      class(training) <- c("gdmData", "data.frame")
      class(testing) <- class(training)
      f <- gdm::gdm(training, geo = !is.null(a$d))
      stopifnot(!is.null(f))
      p <- stats::predict(f, testing)
      record("GDM", stats::predict(f, training), p)
      if (i == 1L) {
        curves[["GDM"]] <<- response_curves(b$pred, p)
        delta[["GDM"]] <<- withr::with_seed(seeds[8], do.call(rbind, lapply(names(b$e), function(j) {
          changed <- testing
          columns <- paste0(c("s1.", "s2."), j)
          changed[columns] <- testing[sample.int(nrow(testing)), columns, drop = FALSE]
          alt <- stats::predict(f, changed)
          data.frame(feature = j, delta_mse = mean((b$y[, "total"] - alt)^2) -
                       mean((b$y[, "total"] - p)^2))
        })))
      }
    })

    rm(native, validation)
    elapsed <- proc.time()[["elapsed"]] - started
    checkpoint <- list(score_parts = scores, prediction_parts = predictions,
      scores = do.call(rbind, scores), predictions = do.call(rbind, predictions), failures = failures,
      partitions = part, inner_sites = inner_groups_sites(part$train, k, seeds[4]),
      set_hash = lapply(design, function(ob) digest::digest(ob$sets, algo = "sha256")),
      coverage = lapply(design, `[[`, "sampling"),
      sampling_time = vapply(design, `[[`, 0.0, "elapsed"),
      recipe = recipe[c("medians", "excluded")], native_elapsed = elapsed,
      response_curves = curves, importance = delta, elapsed = elapsed)
    atomic_save(checkpoint, native_path, "gzip")
  }
  if (native_only) return(invisible(NULL))
  inner <- inner_groups(data, part$train, k, nrow(a$idx), seeds[4])
  for (method in c("Random forest", "Boosted trees")) attempt(method, function() {
    select <- tune_tree(method, inner, seeds[5])
    tuned[[method]] <<- select
    f <- fit_tree(method, a$pred, a$y[, "total"], select$control, seeds[6])
    p <- predict_tree(f, b$pred)
    record(method, predict_tree(f, a$pred), p)
    if (i == 1L) {
      curves[[method]] <<- response_curves(b$pred, p)
      delta[[method]] <<- curve_and_importance(b$pred, function(x) predict_tree(f, x),
                                               b$y[, "total"], seeds[8])
    }
  })
  rm(inner)
  if (data$type == "abundance") attempt("Coherent MS-GDUM", function() {
    q <- msgdum_component_design(a$e, a$idx, coordinates = a$xy, lonlat = !is.null(a$xy))
    v <- msgdum_component_design(b$e, b$idx, coordinates = b$xy, lonlat = !is.null(b$xy), reference = q)
    responses <- msgdum_component_response(a$x, a$idx)
    fit <- msgdum_fit_components(q, responses, ridge = .001)
    pa <- msgdum_predict_components(fit, q)
    pb <- msgdum_predict_components(fit, v)
    stopifnot(max(abs(pb$total - pb$occupancy - pb$heterogeneity)) < 1e-8)
    for (component in colnames(a$y)) {
      record("Coherent MS-GDUM", pa[[component]], pb[[component]], fit$converged, component)
    }
  })

  hash <- lapply(design, function(ob) digest::digest(ob$sets, algo = "sha256"))
  result <- list(scores = do.call(rbind, scores), predictions = do.call(rbind, predictions),
    tuning = tuned, inner_sites = inner_groups_sites(part$train, k, seeds[4]),
    failures = failures, partitions = part, set_hash = hash, recipe = recipe[c("medians", "excluded")],
    coverage = lapply(design, `[[`, "sampling"), sampling_time = vapply(design, `[[`, 0.0, "elapsed"),
    response_curves = curves, importance = delta, elapsed = proc.time()[["elapsed"]] - started)
  atomic_save(result, path, "gzip")
}

failed <- function(i) {
  tryCatch(one(i), error = function(e) {
    message(name, " order ", k, " split ", i, " failed: ", conditionMessage(e))
    writeLines(conditionMessage(e), file.path(out, sprintf("%s-k%d-s%02d-error.txt", name, k, i)))
  })
}
if (workers > 1L) parallel::mclapply(selected_splits, failed, mc.cores = workers,
                                    mc.preschedule = FALSE) else invisible(lapply(selected_splits, failed))
