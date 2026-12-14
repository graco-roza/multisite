# Rscript inventory.R CHECKPOINTS COHORT
args <- commandArgs(TRUE)
store <- args[1L]
cohort <- args[2L]
paths <- list.files(file.path(store, "profiles"), paste0("^", cohort, "-.*[.]rds$"), full.names = TRUE)
profiles <- lapply(paths, readRDS)
jobs <- do.call(rbind, lapply(profiles, function(p) {
  k <- p$selection$orders
  if (length(k)) data.frame(community = p$case$community_id, scenario = p$case$scenario,
                            replicate = p$case$replicate, order = k)
}))
if (is.null(jobs)) {
  jobs <- data.frame(community = character(), scenario = character(),
                     replicate = integer(), order = integer())
}
jobs <- jobs[order(jobs$replicate, jobs$scenario, jobs$order), ]
write.csv(jobs, file.path(store, paste0("jobs-", cohort, ".csv")), row.names = FALSE)
