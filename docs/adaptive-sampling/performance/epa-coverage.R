# Run the coverage diagnostic alone. The result can feed run-uncapped.R.
library(multisite)
out <- commandArgs(TRUE)[1L]
stopifnot(!is.na(out))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
options(multisite.coverage.progress = TRUE)
data(epa_lakes)
raw <- epa_lakes$environment
environment <- data.frame(
  TP = log10(raw$TP), TN = log10(raw$TN), pH = raw$pH,
  conductivity = log10(raw$conductivity), DOC = log1p(raw$DOC),
  lake_area = log10(raw$lake_area), air_temperature = raw$air_temperature,
  agriculture = log1p(raw$agriculture)
)
rownames(environment) <- rownames(raw)
keep <- apply(environment, 1, function(x) all(is.finite(x)))
environment <- environment[keep, , drop = FALSE]
coordinates <- epa_lakes$coordinates[keep, , drop = FALSE]
stopifnot(nrow(environment) == 1055L, identical(rownames(environment), rownames(coordinates)))
timing <- system.time({
  design <- msgdum_sampling(
    environment, order = c(2L, 3L, 6L), coordinates = coordinates,
    geographic = TRUE, lonlat = TRUE, coverage = .80, tolerance = .25,
    min_sets = 1000L, max_sets = Inf, reference_sets = 3000L, audit_sets = 3000L,
    repeats = 5L, exact_pairwise = FALSE, cores = 2L, seed = 123
  )
})
print(timing)
print(summary(design), digits = 7)
write.csv(as.data.frame(summary(design)), file.path(out, "epa-coverage-summary.csv"), row.names = FALSE)
write.csv(design$uncertainty$history, file.path(out, "epa-coverage-checkpoints.csv"), row.names = FALSE)
ggplot2::ggsave(file.path(out, "epa-coverage.png"), plot(design, type = "coverage"),
                width = 8, height = 4.8, dpi = 180, bg = "white")
tmp <- file.path(out, "design-writing.rds")
saveRDS(list(design = design, timing = timing), tmp, compress = FALSE)
stopifnot(file.rename(tmp, file.path(out, "design.rds")))
