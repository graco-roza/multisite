# Run from the repository root with the current package installed.
# Rscript docs/environmental-modelling/run-uncapped.R OUTPUT_DIR [COVERAGE_RDS]
# A supplied coverage result is optional and must match the vignette call.
args <- commandArgs(TRUE)
out <- args[1L]
stopifnot(length(out) == 1L, !is.na(out))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(MULTISITE_EPA_CHECKPOINT_DIR = out)
options(multisite.coverage.progress = TRUE, multisite.bootstrap.progress = TRUE)

vignette <- readLines("vignettes/environmental-modelling.qmd")
starts <- which(vignette == '```{r}')
ends <- which(vignette == '```')
chunk <- function(label) {
  marker <- match(paste0("#| label: ", label), vignette)
  stopifnot(!is.na(marker))
  source <- vignette[(max(starts[starts < marker]) + 1L):(min(ends[ends > marker]) - 1L)]
  parse(text = source)
}
run <- function(label) eval(chunk(label), envir = .GlobalEnv)
run("setup")
run("epa-data")
run("epa-orders")
if (length(args) > 1L && !file.exists(file.path(out, "coverage.rds"))) {
  eval(chunk("epa-coverage")[[1L]], envir = .GlobalEnv)
  proof <- readRDS(args[2L])
  d <- proof$design
  distances <- as.dist(coords_dist(coordinates, lonlat = TRUE))
  stopifnot(identical(d$orders, orders), identical(d$seed, 123), d$target == .8,
    identical(as.vector(d$environmental_scaling$environment), as.vector(scale(environment))),
    identical(d$geographic_scaling, c(mean(distances), sd(distances))),
    all(vapply(d$controls, function(z) {
      z$min_sets == 1000 && is.infinite(z$max_sets) && z$tolerance == .25 &&
        z$reference_sets == 3000 && z$audit_sets == 3000 && !z$exact_pairwise
    }, logical(1))),
    d$uncertainty$repeats == 5L)
  saveRDS(list(settings = design_settings, value = d, elapsed = proof$timing),
          file.path(out, "coverage.rds"))
}

run("epa-coverage")
run("epa-models")

stability <- lapply(orders, function(k) {
  model <- models[[as.character(k)]]
  baseline <- analysis_stage(paste0("baseline-", k), list(design_settings, community, k, 12000),
    msgdum(community, environment, order = k, type = "abundance",
      coordinates = coordinates, geographic = TRUE, lonlat = TRUE,
      position = "linear", sampling = "random", n_sets = 12000, seed = 123))
  estimate <- msgdum_effects(model)
  initial <- msgdum_effects(baseline)
  common <- baseline$training$design
  difference <- msgdum_predict(model$engine, common) - predict(baseline)
  coefs <- model$engine$coef - baseline$engine$coef
  data.frame(order = k, combinations = fit_budgets[as.character(k)], baseline = 12000,
    prediction_rms_difference = sqrt(mean(difference^2)),
    max_prediction_difference = max(abs(difference)),
    position_rms_difference = sqrt(mean((estimate$position$estimate - initial$position$estimate)^2)),
    spread_rms_difference = sqrt(mean((estimate$spread$transformation - initial$spread$transformation)^2)),
    all_coefficient_rms_difference = sqrt(mean(coefs^2)))
})
utils::write.csv(do.call(rbind, stability), file.path(out, "budget-stability.csv"), row.names = FALSE)
utils::write.csv(as.data.frame(summary(design)), file.path(out, "coverage-summary.csv"), row.names = FALSE)

run("epa-validation")
partitions <- lapply(validation, function(v) v$partitions)
stopifnot(all(vapply(partitions, identical, logical(1), y = partitions[[1L]])),
          all(vapply(partitions[[1L]], function(z) length(intersect(z$train, z$test)) == 0L,
                     logical(1))))
performance <- do.call(rbind, lapply(names(models), function(k) {
  full <- summary(models[[k]])$metrics
  cv <- validation[[k]]$scores
  data.frame(order = as.integer(k), groups = fit_budgets[k], in_sample_D2 = full$D2,
    in_sample_RMSE = full$RMSE, median_held_out_D2 = median(cv$D2),
    median_held_out_RMSE = median(cv$RMSE), validation_converged = sum(cv$converged))
}))
validation_groups <- do.call(rbind, lapply(names(validation), function(k) {
  v <- validation[[k]]
  d <- v$sampling_diagnostics
  data.frame(order = as.integer(k), split = seq_along(d$training),
    training = vapply(d$training, function(z) z$n_sets, numeric(1)),
    training_audit = vapply(d$training, function(z) z$fresh_audit[["coverage"]], numeric(1)),
    validation = vapply(d$validation, function(z) z$n_sets, numeric(1)),
    validation_audit = vapply(d$validation, function(z) z$fresh_audit[["coverage"]], numeric(1)))
}))
utils::write.csv(performance, file.path(out, "performance.csv"), row.names = FALSE)
utils::write.csv(validation_groups, file.path(out, "validation-budgets.csv"), row.names = FALSE)
scores <- do.call(rbind, lapply(names(validation), function(k) {
  data.frame(order = as.integer(k), validation[[k]]$scores)
}))
utils::write.csv(scores, file.path(out, "validation-scores.csv"), row.names = FALSE)

# Save each order separately during the long run. A common seed reproduces
# the shared weights and draw seeds of the vignette's single multi-order call.
bootstrap_settings <- list(design_settings, community, lapply(models, model_checkpoint), 99L, 0.90, 111)
uncertainty <- analysis_stage("bootstrap", bootstrap_settings, {
  pieces <- lapply(names(models), function(k) {
    analysis_stage(paste0("bootstrap-", k),
      list(design_settings, community, model_checkpoint(models[[k]]), 99L, 0.90, 111),
      msgdum_bootstrap(models[[k]], draws = 99L, level = 0.90, seed = 111))
  })
  reference <- pieces[[1L]]
  stopifnot(all(vapply(pieces, function(x) {
    identical(x$site_weights, reference$site_weights) &&
      identical(x$group_seeds, reference$group_seeds)
  }, logical(1))))
  reference$results <- do.call(c, lapply(pieces, "[[", "results"))
  reference
})
bootstrap <- do.call(rbind, lapply(uncertainty$results, function(x) {
  data.frame(order = x$order, converged = sum(x$converged), draws = uncertainty$draws)
}))
utils::write.csv(bootstrap, file.path(out, "bootstrap-convergence.csv"), row.names = FALSE)
effects <- lapply(models, msgdum_effects, uncertainty = uncertainty)
position <- do.call(rbind, lapply(effects, "[[", "position"))
spread <- do.call(rbind, lapply(effects, function(x) {
  x$spread[!duplicated(x$spread$predictor, fromLast = TRUE), ]
}))
utils::write.csv(position, file.path(out, "position-intervals.csv"), row.names = FALSE)
utils::write.csv(spread, file.path(out, "spread-endpoints.csv"), row.names = FALSE)
timing <- do.call(rbind, lapply(list.files(out, pattern = "\\.rds$", full.names = TRUE), function(file) {
  data.frame(stage = tools::file_path_sans_ext(basename(file)),
             elapsed_seconds = readRDS(file)$elapsed[["elapsed"]])
}))
utils::write.csv(timing, file.path(out, "runtime.csv"), row.names = FALSE)
