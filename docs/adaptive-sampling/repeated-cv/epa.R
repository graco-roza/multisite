library(multisite)
options(warn = 1)
args <- commandArgs(trailingOnly = TRUE)
out <- args[[1L]]
cores <- as.integer(args[[2L]])
data(epa_lakes)

environment <- with(epa_lakes$environment, data.frame(
  TP = log10(TP), TN = log10(TN), Chla = log10(Chla),
  lake_area = log10(lake_area), elevation = asinh(elevation), ANC = asinh(ANC)))
rownames(environment) <- rownames(epa_lakes$environment)
community <- epa_lakes$community
coordinates <- epa_lakes$coordinates
orders <- c(2L, 3L, 5L, 8L)
writeLines(names(environment), file.path(out, "predictors.txt"))
writeLines(capture.output(sessionInfo()), file.path(out, "session-info.txt"))
write <- function(x, name) utils::write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)

fold_summary <- function(cv, partition) {
  items <- cv$sampling_diagnostics[[partition]]
  do.call(rbind, lapply(seq_along(items), function(i) {
    z <- items[[i]]
    p <- cv$partitions[[i]]
    data.frame(order = z$order, repeat_id = p$repeat_id, fold = p$fold,
      partition, n_sites = z$n_sites, selected = z$n_sets, possible = z$total_combinations,
      audit_coverage = unname(z$fresh_audit[["coverage"]]), audit_passed = z$audit_passed,
      termination = z$termination, z$budget[setdiff(names(z$budget), c("order", "mean_budget"))])
  }))
}

for (k in orders) {
  message("Order ", k, ": sampling and fitting")
  control <- list(repeats = 30L, cores = cores, reference_sets = 1500L, audit_sets = 3000L,
                  max_sets = if (k == 2L) 600000L else 24000L)
  initial <- 3000L
  start <- proc.time()[["elapsed"]]
  design <- do.call(msgdum_sampling, c(list(environment = environment, order = k,
    min_sets = initial, coordinates = coordinates, lonlat = TRUE, geographic = TRUE,
    coverage = .95, seed = 123), control))
  sampled <- proc.time()[["elapsed"]]
  write(design$uncertainty$history, paste0("history-", k))
  write(design$uncertainty$summary, paste0("curves-", k))
  write(design$uncertainty$selection, paste0("selection-", k))
  write(as.data.frame(summary(design)), paste0("audit-", k))

  # These inputs match the design exactly. Reuse its fresh draw for the
  # full-data fit only. Cross-validation samples inside each partition.
  settings <- multisite:::.msgdum_input(community, environment, coordinates, TRUE, TRUE,
                                         k, "auto", initial, NULL, .001)
  settings <- multisite:::.msgdum_auto_settings(settings, .95, control)
  settings$type <- "abundance"
  settings$architecture <- "coherent"
  settings$model <- "additive"
  prepared <- multisite:::.msgdum_prepare(settings, seq_len(nrow(community)), "auto", initial,
    sets = multisite:::.msgdum_adaptive_result(design, k))
  design$results <- lapply(design$results, function(z) {
    z[c("sets", "fresh_sets", "weights", "fresh_weights", "space", "audit_space")] <- NULL
    z
  })
  saveRDS(design, file.path(out, paste0("design-", k, ".rds")))
  fit <- multisite:::.msgdum_fit(settings, prepared)
  model <- structure(list(settings = settings), class = "msgdum")
  write(data.frame(order = k, converged = fit$converged,
    multisite:::.msgdum_scores(prepared, msgdum_predict_components(fit, prepared$design))),
    paste0("full-fit-", k))
  rm(prepared, design, fit)
  invisible(gc())

  fitted <- proc.time()[["elapsed"]]
  message("Order ", k, ": cross-validation")
  cv <- msgdum_cv(model, method = "repeated_random", repeats = 5L, test_fraction = .3,
                  sampling = "auto", validation_sampling = "auto", seed = 123)
  write(cv$scores, paste0("scores-", k))
  write(rbind(fold_summary(cv, "training"), fold_summary(cv, "validation")), paste0("folds-", k))
  saveRDS(cv[c("scores", "predictions", "order", "method", "repeats")],
    file.path(out, paste0("predictions-", k, ".rds")))
  write(data.frame(order = k, sampling_seconds = sampled - start,
    full_fit_seconds = fitted - sampled, cv_seconds = proc.time()[["elapsed"]] - fitted),
    paste0("runtime-", k))
  rm(cv)
  invisible(gc())
}
