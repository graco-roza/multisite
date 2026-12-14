# Run from the repository root with the benchmark commit's multisite installed.
# Rscript docs/adaptive-sampling/epa-budget-validation/run.R /path/to/checkpoints [plans|fit|report|all]
library(multisite)

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 1L)
checkpoints <- normalizePath(args[1L], mustWork = FALSE)
stage <- if (length(args) >= 2L) match.arg(args[2L], c("plans", "fit", "report", "all")) else "all"
output <- "docs/adaptive-sampling/epa-budget-validation"
dir.create(checkpoints, recursive = TRUE, showWarnings = FALSE)
ms <- asNamespace("multisite")
orders <- c(2L, 3L, 6L)
multipliers <- c(.10, .25, .50, 1, 2, 4)
evaluation_sizes <- c(250000L, 1000000L)
fit_seeds <- 20261214L + seq_len(5L)
ridge <- 0

data(epa_lakes)
raw <- epa_lakes$environment
environment <- with(raw, data.frame(
  TP = log10(TP), TN = log10(TN), pH = pH, conductivity = log10(conductivity),
  DOC = log1p(DOC), lake_area = log10(lake_area),
  air_temperature = air_temperature, agriculture = log1p(agriculture)
))
rownames(environment) <- rownames(raw)
keep <- rowSums(!is.finite(as.matrix(environment))) == 0L
environment <- environment[keep, , drop = FALSE]
community <- epa_lakes$community[keep, , drop = FALSE]
coordinates <- epa_lakes$coordinates[keep, , drop = FALSE]
stopifnot(nrow(community) == 1055L, ncol(environment) == 8L,
          identical(rownames(community), rownames(environment)),
          identical(rownames(coordinates), rownames(environment)),
          all(rowSums(community) > 0))

settings <- list(algorithm = "epa-no-ridge-v1", source = packageVersion("multisite"),
                 sites = rownames(community), orders = orders, ridge = ridge,
                 evaluation_sizes = evaluation_sizes, fit_seeds = fit_seeds)
checkpoint_settings <- file.path(checkpoints, "settings.rds")
if (file.exists(checkpoint_settings)) {
  stopifnot(identical(readRDS(checkpoint_settings), settings))
} else saveRDS(settings, checkpoint_settings)

write_csv <- function(data, name) {
  utils::write.csv(data, file.path(output, paste0(name, ".csv")), row.names = FALSE)
}
save_checkpoint <- function(value, file) {
  temporary <- tempfile(tmpdir = dirname(file))
  on.exit(unlink(temporary))
  saveRDS(value, temporary)
  stopifnot(file.rename(temporary, file))
}
measure <- function(action) {
  warnings <- character()
  elapsed <- system.time(value <- tryCatch(
    withCallingHandlers(action(), warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = identity))[["elapsed"]]
  list(value = value, elapsed = elapsed, warnings = warnings)
}

plan_file <- file.path(checkpoints, "plans.rds")
if (stage %in% c("plans", "all") && !file.exists(plan_file)) {
  plans <- setNames(lapply(orders, function(k) {
    measure(function() msgdum_start(
      community, environment, order = k, type = "abundance",
      coordinates = coordinates, geographic = TRUE, lonlat = TRUE,
      position = "linear", ridge = ridge, target = .80, fit = FALSE, seed = 123
    ))
  }), orders)
  stopifnot(!any(vapply(plans, function(p) inherits(p$value, "error"), logical(1))))
  save_checkpoint(plans, plan_file)
}
plans <- readRDS(plan_file)
plan_table <- do.call(rbind, lapply(plans, function(p) {
  obj <- p$value
  cbind(obj$plan, obj$audit, reference_sufficient = obj$reference_diagnostics$sufficient_precision,
        diagnostic_seconds = p$elapsed, warnings = paste(p$warnings, collapse = " | "))
}))
write_csv(plan_table, "sampling-plans")
write_csv(do.call(rbind, lapply(orders, function(k) {
  p <- plans[[as.character(k)]]$value
  data.frame(order = k, p$uniform_geometry)
})), "geometry-pilots")

budget_grid <- do.call(rbind, lapply(orders, function(k) {
  p <- plans[[as.character(k)]]$value$plan
  M <- p$estimated_uniform_sets
  requested <- c(p$n_sets, ceiling(M * multipliers))
  actual <- if (k == 2L) pmin(requested, choose(nrow(community), 2)) else requested
  data.frame(order = k, multiplier = c("start", format(multipliers, trim = TRUE)),
             requested = requested, budget = actual, possible = choose(nrow(community), k),
             exact = is.finite(actual) & k == 2L & actual == choose(nrow(community), 2))
}))
write_csv(budget_grid, "budget-grid")
print(plan_table)
print(budget_grid)
if (stage == "plans") quit(save = "no")

if (stage %in% c("fit", "all")) {
  source(file.path(output, "fit.R"), local = TRUE)
}
if (stage %in% c("report", "all")) {
  source(file.path(output, "report.R"), local = TRUE)
}
