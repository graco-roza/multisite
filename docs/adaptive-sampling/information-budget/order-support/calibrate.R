# Rscript calibrate.R CHECKPOINTS
store <- commandArgs(TRUE)[1L]
paths <- function(cohort) list.files(store, paste0("^", cohort, "-.*-result\\.rds$"),
                                     full.names = TRUE)
r <- paths("development")
if (length(r) != 32L) stop("Development still has unresolved or pending conditions.")
results <- lapply(r, readRDS)
combine <- do.call(rbind, lapply(results, function(d) {
  if (is.null(d$results)) return(NULL)
  r <- subset(d$results, !exact & budget == recommended)
  if (nrow(r)) cbind(id = d$case$id, order = d$case$order, r)
}))
if (is.null(combine)) stop("No random recommendation has been verified.")
coverage <- do.call(rbind, lapply(results, function(d) {
  data.frame(id = d$case$id, key = d$budget$key, exact = d$budget$budget == d$budget$possible,
             referenced = d$reference_status == "converged")
}))
conditions <- aggregate(cbind(pass = as.numeric(pass), budget) ~ id + key, combine, mean)
stats <- aggregate(cbind(recovery = pass, mean_draws = budget) ~ key, conditions, mean)
count <- as.data.frame(table(conditions$key), stringsAsFactors = FALSE)
names(count) <- c("key", "n_assessed_random")
decisions <- merge(stats, count)
names(coverage)[names(coverage) == "exact"] <- "enumerated"
for (j in seq_len(nrow(decisions))) {
  z <- coverage[coverage$key == decisions$key[j], ]
  decisions$n_unassessed[j] <- sum(!z$referenced | is.na(z$enumerated)) +
    max(0, sum(z$referenced & z$enumerated %in% FALSE) - decisions$n_assessed_random[j])
}
write.csv(decisions, file.path(store, "simulation-calibration.csv"), row.names = FALSE)
approximate <- subset(decisions, grepl("^supported", key) & recovery >= .90 & n_unassessed == 0L)
if (!nrow(approximate)) stop("Development established no supported precision calibration.")
planned <- approximate[order(approximate$mean_draws, -approximate$recovery), ][1L, ]
saveRDS(planned, file.path(store, "simulation-calibration.rds"))
print(planned)
