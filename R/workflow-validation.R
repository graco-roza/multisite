#' Cross-validate a multisite model
#'
#' Split sites before making groups. Each validation group contains only
#' sites left out of that fit. Cross-validated explained deviance compares
#' predictions with the training mean and can be negative.
#'
#' @param model A fit from [msgdum()] or [msgdum_components()].
#' @param folds Number of folds (default five), or one fold label per
#'   site for a custom partition. Every training partition needs at
#'   least four sites and every validation fold needs at least `order` sites.
#' @param method `"kfold"` randomly partitions sites into disjoint folds
#'   (default). `"repeated_random"` repeats a random train/validation split.
#'   `"spatial"` uses supplied fold labels or spatial bands from projected
#'   coordinates stored by the model.
#' @param repeats Number of partitions or random splits. Defaults to ten
#'   for repeated random cross-validation and one otherwise. Supplied fold
#'   labels define a single partition.
#' @param test_fraction Fraction of sites to validate per repeated random
#'   split. Defaults to 0.3. `folds` is unused in this mode.
#' @param sampling,n_sets,strata Training sampler, budget and environmental
#'   strata, as in [msgdum()]. Defaults are inherited from the fitted model.
#' @param validation_sampling Sampler for validation groups. Defaults to
#'   `"auto"` for adaptive training and `"random"` otherwise. Set it
#'   explicitly to keep the validation design fixed across training samplers.
#' @param coverage,sampling_control Adaptive training controls from [msgdum()].
#'   Defaults are inherited from the fitted model.
#' @param validation_n_sets Initial budget for adaptive validation, or fixed
#'   budget for other sampled designs. Defaults to `n_sets`.
#' @param validation_sampling_control Adaptive validation controls. Defaults
#'   to the training controls. The `repeats` in either sampling control list
#'   determines budget replication, separately from cross-validation splits.
#' @param seed Optional random seed.
#' @returns A `msgdum_cv` object containing fold-level `scores`,
#'   observed and predicted values, and training and validation site IDs
#'   for each fit. With adaptive sampling, `sampling_diagnostics$training` and
#'   `sampling_diagnostics$validation` contain per-fold budgets, site counts,
#'   possible combinations, independent audit coverage, and budget intervals
#'   and convergence rates when repeated. Validation coverage uses scaling
#'   estimated within validation sites. Predictions reuse all training bases
#'   and geographic scaling.
#'
#'   Each fold and component also reports Pearson and Spearman correlations,
#'   mean prediction minus observation (bias), standard deviations and the
#'   ratio of predicted to observed variance. Diagnostics use sampling weights
#'   for unequal-probability designs. Weighted Spearman is Pearson correlation
#'   of weighted midranks (cumulative weight below a value plus half the
#'   weight tied at it). Undefined correlations and ratios return `NA`.
#'   Use [plot()] for scores or observed-versus-predicted values.
#' @seealso [msgdum_folds()], [msgdum_validate_components()]
#' @examples
#' data(epa_lakes)
#' nutrients <- log10(epa_lakes$environment[c("TP", "TN", "Chla")])
#' model <- msgdum(epa_lakes$community, nutrients, seed = 13)
#' cv <- msgdum_cv(model, folds = 5, seed = 12)
#' plot(cv)
#' @export
msgdum_cv <- function(model, folds = 5L, method = c("kfold", "repeated_random", "spatial"),
                      repeats = if (method == "repeated_random") 10L else 1L,
                      test_fraction = 0.3, sampling = model$settings$sampling,
                      n_sets = model$settings$n_sets, seed = NULL, strata = model$settings$strata,
                      validation_sampling = if (sampling == "auto") "auto" else "random",
                      validation_n_sets = n_sets,
                      coverage = if (is.null(model$settings$coverage)) .95 else model$settings$coverage,
                      sampling_control = model$settings$sampling_control,
                      validation_sampling_control = sampling_control) {
  if (inherits(model, "msgdum_orders")) return(.by_order(msgdum_cv, match.call(), model, parent.frame()))
  if (!inherits(model, "msgdum")) stop("Supply a model fitted with msgdum() or msgdum_components().", call. = FALSE)
  x <- .msgdum_auto_settings(model$settings, coverage, sampling_control)
  method <- match.arg(method)
  repeats <- .set_design_integer(repeats, "repeats")
  if (!identical(sampling, "plan")) sampling <- .msgdum_sampling(sampling)
  if (sampling == "plan" && is.null(x$plan)) stop("The model was not fitted with a sampling plan.", call. = FALSE)
  validation_sampling <- .msgdum_sampling(validation_sampling)
  validation_settings <- .msgdum_auto_settings(x, coverage, validation_sampling_control)
  n_sets <- .set_design_integer(n_sets, "n_sets")
  validation_n_sets <- .set_design_integer(validation_n_sets, "validation_n_sets")
  n <- nrow(x$community)
  if (!is.null(strata) && (length(strata) != n || anyNA(strata))) {
    stop("Supply one non-missing stratum label per site.", call. = FALSE)
  }
  x$strata <- validation_settings$strata <- strata
  draw <- function() {
    partitions <- .msgdum_partitions(x, folds, method, repeats, test_fraction)
    # Separate draw seeds keep validation groups comparable across training samplers.
    seeds <- matrix(sample.int(.Machine$integer.max, 2L * length(partitions)), ncol = 2L)
    results <- lapply(seq_along(partitions), function(i) {
      part <- partitions[[i]]
      train <- withr::with_seed(seeds[i, 1L], .msgdum_prepare(x, part$train, sampling, n_sets))
      ref <- if (is.null(x$architecture)) train$base else train$design
      test <- withr::with_seed(seeds[i, 2L],
        .msgdum_prepare(validation_settings, part$test, validation_sampling, validation_n_sets,
                        reference = ref))
      fit <- .msgdum_fit(x, train)
      if (is.null(x$architecture)) {
        prediction <- msgdum_predict(fit, test$design)
        predictions <- data.frame(component = "total", observed = test$response,
                                   predicted = prediction, weight = test$weights)
      } else {
        prediction <- msgdum_predict_components(fit, test$design)
        predictions <- do.call(rbind, lapply(colnames(test$response), function(name) {
          data.frame(component = name, observed = test$response[, name],
                     predicted = prediction[[name]], weight = test$weights)
        }))
      }
      score <- .msgdum_scores(train, prediction, test)
      prediction_stats <- lapply(score$component, function(component) {
        d <- predictions[predictions$component == component, , drop = FALSE]
        .prediction_diagnostics(d$observed, d$predicted, d$weight)
      })
      score <- cbind(score, do.call(rbind, prediction_stats))
      list(score = data.frame(repeat_id = part$repeat_id, fold = part$fold, score,
                               converged = fit$converged),
           predictions = data.frame(repeat_id = part$repeat_id, fold = part$fold, predictions),
           training_sampling = train$sampling_diagnostics,
           validation_sampling = test$sampling_diagnostics)
    })
    diagnostics <- if (sampling == "auto" || validation_sampling == "auto") {
      list(sampling_diagnostics = list(training = lapply(results, "[[", "training_sampling"),
                                       validation = lapply(results, "[[", "validation_sampling")))
    }
    structure(c(list(scores = do.call(rbind, lapply(results, "[[", "score")),
                   predictions = do.call(rbind, lapply(results, "[[", "predictions")),
                   partitions = partitions, order = x$order, method = method, repeats = repeats,
                   sampling = sampling, validation_sampling = validation_sampling), diagnostics),
              class = "msgdum_cv")
  }
  if (is.null(seed)) draw() else withr::with_seed(seed, draw())
}

.prediction_diagnostics <- function(observed, predicted, weights = rep(1, length(observed))) {
  valid <- is.finite(observed) & is.finite(predicted) & is.finite(weights) & weights > 0
  observed <- observed[valid]
  predicted <- predicted[valid]
  weights <- weights[valid]
  out <- data.frame(pearson = NA_real_, spearman = NA_real_, bias = NA_real_,
                    observed_sd = NA_real_, predicted_sd = NA_real_, variance_ratio = NA_real_)
  if (!length(weights)) return(out)
  w <- weights / sum(weights)
  out$bias <- sum(w * (predicted - observed))
  if (length(w) < 2L) return(out)
  # This denominator reduces to the usual sample variance for equal weights.
  correction <- 1 - sum(w^2)
  if (correction <= 0) return(out)
  cross <- function(x, y) sum(w * x * y) / correction
  centre <- function(x) if (all(x == x[1L])) x - x[1L] else x - sum(w * x)
  midrank <- function(x) {
    ix <- order(x)
    ends <- cumsum(rle(x[ix])$lengths)
    cumulative <- c(0, cumsum(w[ix])[ends])
    ranks <- x
    ranks[ix] <- rep((utils::head(cumulative, -1L) + utils::tail(cumulative, -1L)) / 2, diff(c(0, ends)))
    centre(ranks)
  }
  xo <- centre(observed)
  xp <- centre(predicted)
  vo <- cross(xo, xo)
  vp <- cross(xp, xp)
  out$observed_sd <- sqrt(vo)
  out$predicted_sd <- sqrt(vp)
  if (vo > 0) out$variance_ratio <- vp / vo
  if (vo > 0 && vp > 0) {
    out$pearson <- cross(xo, xp) / sqrt(vo * vp)
    ro <- midrank(observed)
    rp <- midrank(predicted)
    out$spearman <- cross(ro, rp) / sqrt(cross(ro, ro) * cross(rp, rp))
  }
  out
}

.msgdum_partitions <- function(x, folds, method, repeats, test_fraction) {
  n <- nrow(x$community)
  ids <- seq_len(n)
  partition <- function(test, repeat_id, fold) {
    train <- setdiff(ids, test)
    if (length(test) < x$order || length(train) < max(4L, x$order)) {
      stop("Too few sites in a fold for this order. Use larger validation folds or a lower order.",
           call. = FALSE)
    }
    list(train = train, test = sort(test), repeat_id = repeat_id, fold = fold)
  }
  if (method == "repeated_random") {
    if (length(test_fraction) != 1L || !is.numeric(test_fraction) ||
        !is.finite(test_fraction) || test_fraction <= 0 || test_fraction >= 1) {
      stop("Choose a test_fraction between zero and one.", call. = FALSE)
    }
    return(lapply(seq_len(repeats), function(j) {
      partition(sample.int(n, round(n * test_fraction)), j, 1L)
    }))
  }
  if (length(folds) == 1L) {
    xy <- NULL
    if (method == "spatial") {
      xy <- x$coordinates
      if (is.null(xy) || x$lonlat) {
        stop("For spatial cross-validation, supply fold labels or fit the model with projected coordinates.",
             call. = FALSE)
      }
    }
    labels <- msgdum_folds(n, blocks = folds, repeats = repeats, coordinates = xy)
  } else {
    if (length(folds) != n || anyNA(folds) || length(unique(folds)) < 2L || repeats != 1L) {
      stop("Use at least two fold labels, one per site, and repeats = 1 for a custom partition.",
           call. = FALSE)
    }
    labels <- matrix(as.character(folds), ncol = 1L)
  }
  unlist(lapply(seq_len(ncol(labels)), function(j) {
    label <- labels[, j]
    lapply(unique(label), function(f) partition(which(label == f), j, f))
  }), recursive = FALSE)
}

#' Estimate predictor importance for a multisite model
#'
#' Allocate explained deviance among predictors. The default uses the same
#' groups of sites used for model fitting. Predictor importance can be
#' negative. Correlated predictors can share contributions, and importance
#' measures association with the response.
#'
#' @inheritParams msgdum_cv
#' @param permutations Number of permutations when there are too many
#'   predictors for exact allocation. Defaults to 200.
#' @returns A `msgdum_importance` object with a `predictors` table,
#'   contributions separated into spread and position in `terms`, and
#'   calculation `diagnostics`. Use [plot()] to display predictor totals.
#' @seealso [msgdum_within_order_importance()], [msgdum_component_importance()]
#' @examples
#' data(epa_lakes)
#' nutrients <- log10(epa_lakes$environment[c("TP", "TN", "Chla")])
#' model <- msgdum(epa_lakes$community, nutrients, seed = 13)
#' plot(msgdum_importance(model))
#' @export
msgdum_importance <- function(model, permutations = 200L, seed = NULL) {
  if (inherits(model, "msgdum_orders")) return(.by_order(msgdum_importance, match.call(), model, parent.frame()))
  if (!inherits(model, "msgdum")) stop("Supply a model fitted with msgdum() or msgdum_components().", call. = FALSE)
  training <- model$training
  calculate <- function() {
    if (is.null(model$settings$architecture)) {
      design <- .gdum_materialize(training$design)
      result <- msgdum_within_order_importance(model$engine, design, training$response,
        trials = training$trials, sampling_weights = training$weights,
        permutations = permutations, exact_max = 4L, failure = "warn")
      predictors <- data.frame(predictor = names(result$predictors$absolute),
                               absolute = unname(result$predictors$absolute),
                               response = "total")
    } else {
      result <- msgdum_component_importance(model$engine, training$design, training$response,
        permutations = permutations, evaluation_sampling_weights = training$weights)
      predictors <- result$predictors
    }
    structure(list(predictors = predictors, terms = result$hierarchy,
                   diagnostics = result$diagnostics), class = "msgdum_importance")
  }
  if (is.null(seed)) calculate() else withr::with_seed(seed, calculate())
}

# Median scores over validation partitions.
.cv_summary <- function(x) {
  d <- x$scores
  do.call(rbind, lapply(unique(d$component), function(component) {
    i <- d$component == component
    middle <- function(name) stats::median(d[[name]][i], na.rm = TRUE)
    data.frame(component = component, partitions = sum(i), D2 = middle("D2"), RMSE = middle("RMSE"),
               pearson = middle("pearson"), converged = sum(d$converged[i]))
  }))
}

#' @export
print.msgdum_cv <- function(x, digits = 3L, ...) {
  cat("Cross-validation of multisite GDUM, order ", x$order, " (", x$method, ")\n",
      "Median scores over validation partitions\n\n", sep = "")
  d <- .cv_summary(x)
  score <- c("D2", "RMSE", "pearson")
  d[score] <- lapply(d[score], round, digits = digits)
  print(d, row.names = FALSE)
  invisible(x)
}

#' @export
print.msgdum_importance <- function(x, digits = 3L, ...) {
  cat("Contribution of each predictor to explained deviance\n\n")
  d <- x$predictors
  numeric <- vapply(d, is.double, NA)
  d[numeric] <- lapply(d[numeric], round, digits = digits)
  print(d, row.names = FALSE)
  invisible(x)
}
