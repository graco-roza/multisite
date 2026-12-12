# Run from the repository root with multisite installed.
# Rscript docs/environmental-modelling/compare-predictors.R OUTPUT_DIR
out <- commandArgs(TRUE)[1L]
stopifnot(length(out) == 1L, !is.na(out))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
library(multisite)
data(epa_lakes)

raw <- epa_lakes$environment
expanded <- data.frame(
  TP = log10(raw$TP), TN = log10(raw$TN), pH = raw$pH,
  conductivity = log10(raw$conductivity), DOC = log1p(raw$DOC),
  lake_area = log10(raw$lake_area), air_temperature = raw$air_temperature,
  agriculture = log1p(raw$agriculture), row.names = rownames(raw)
)
keep <- apply(expanded, 1, function(x) all(is.finite(x)))
expanded <- expanded[keep, , drop = FALSE]
original <- log10(raw[keep, c("TP", "TN", "Chla")])
community <- epa_lakes$community[keep, , drop = FALSE]
coordinates <- epa_lakes$coordinates[keep, , drop = FALSE]
stopifnot(identical(rownames(community), rownames(expanded)),
          identical(rownames(community), rownames(original)),
          identical(rownames(community), rownames(coordinates)),
          all(is.finite(as.matrix(original))))

skew <- function(x) mean(as.numeric(scale(x))^3)
distributions <- data.frame(
  predictor = names(expanded),
  raw_min = vapply(raw[keep, names(expanded)], min, numeric(1)),
  raw_max = vapply(raw[keep, names(expanded)], max, numeric(1)),
  raw_skew = vapply(raw[keep, names(expanded)], skew, numeric(1)),
  transformed_skew = vapply(expanded, skew, numeric(1))
)
write.csv(distributions, file.path(out, "predictor-distributions.csv"), row.names = FALSE)

orders <- c(2L, 3L, 6L)
run_order <- function(k) {
  models <- lapply(list(original = original, expanded = expanded), function(e) {
    msgdum(community, e, order = k, type = "abundance", coordinates = coordinates,
           geographic = TRUE, lonlat = TRUE, position = "linear",
           n_sets = 12000L, sampling = "random", seed = 123)
  })
  stopifnot(identical(models$original$training$design$idx, models$expanded$training$design$idx))
  partition <- withr::with_seed(123, {
    parts <- multisite:::.msgdum_partitions(models$expanded$settings, 5L, "repeated_random", 3L, .3)
    list(parts = parts, seeds = matrix(sample.int(.Machine$integer.max, 2L * length(parts)), ncol = 2L))
  })
  # Draw each training and validation group matrix once and pass it to both fits.
  parts <- lapply(seq_along(partition$parts), function(i) {
    part <- partition$parts[[i]]
    stopifnot(length(intersect(part$train, part$test)) == 0L)
    groups <- function(sites, seed) {
      idx <- sample_sets(length(sites), k, M = 3000L, seed = seed)
      list(idx = idx, weights = rep(1, nrow(idx)))
    }
    part$train_groups <- groups(part$train, partition$seeds[i, 1L])
    part$test_groups <- groups(part$test, partition$seeds[i, 2L])
    part
  })
  out <- lapply(names(models), function(name) {
    model <- models[[name]]
    s <- model$settings
    fit_scores <- summary(model)$metrics
    fits <- lapply(parts, function(p) {
      train <- multisite:::.msgdum_prepare(s, p$train, "random", 3000L, sets = p$train_groups)
      test <- multisite:::.msgdum_prepare(s, p$test, "random", 3000L, reference = train$base,
                                         sets = p$test_groups)
      f <- multisite:::.msgdum_fit(s, train)
      prediction <- msgdum_predict(f, test$design)
      score <- multisite:::.msgdum_scores(train, prediction, test)
      data.frame(split = p$repeat_id, D2 = score$D2, RMSE = score$RMSE, converged = f$converged)
    })
    folds <- do.call(rbind, fits)
    cv <- msgdum_cv(model, method = "repeated_random", repeats = 3L, test_fraction = .3,
                    sampling = "random", n_sets = 3000L, validation_sampling = "random",
                    validation_n_sets = 3000L, seed = 123)
    stopifnot(identical(cv$partitions, partition$parts),
              isTRUE(all.equal(folds$D2, cv$scores$D2)),
              isTRUE(all.equal(folds$RMSE, cv$scores$RMSE)))
    list(
      full = data.frame(model = name, order = k, predictors = ncol(s$environment),
                        sites = nrow(community), in_sample_D2 = fit_scores$D2,
                        in_sample_RMSE = fit_scores$RMSE,
                        median_held_out_D2 = median(folds$D2), median_held_out_RMSE = median(folds$RMSE)),
      folds = cbind(model = name, order = k, folds)
    )
  })
  list(summary = do.call(rbind, lapply(out, "[[", "full")),
       folds = do.call(rbind, lapply(out, "[[", "folds")))
}
results <- lapply(orders, run_order)
summary <- do.call(rbind, lapply(results, "[[", "summary"))
write.csv(summary, file.path(out, "predictor-comparison.csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(results, "[[", "folds")),
          file.path(out, "predictor-comparison-splits.csv"), row.names = FALSE)
print(summary, row.names = FALSE)
