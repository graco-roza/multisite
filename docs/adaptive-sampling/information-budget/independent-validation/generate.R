# Rscript generate.R CHECKPOINTS
root <- "docs/adaptive-sampling/information-budget/independent-validation"
source(file.path(root, "design.R"))
source(file.path(root, "common.R"))
store <- commandArgs(TRUE)[1L]
for (cohort in c("calibration", "validation")) {
  cases <- validation_communities(cohort)
  for (i in seq_len(nrow(cases))) {
    d <- cases[i, , drop = FALSE]
    invisible(load_validation_community(d, store))
  }
  write.csv(cases, file.path(store, paste0("simulation-design-", cohort, ".csv")), row.names = FALSE)
  message(cohort, ": ", nrow(cases), " independent communities generated.")
}
