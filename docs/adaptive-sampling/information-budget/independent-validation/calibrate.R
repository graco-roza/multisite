# Rscript calibrate.R CHECKPOINTS
root <- "docs/adaptive-sampling/information-budget/independent-validation"
source(file.path(root, "design.R"))
source(file.path(root, "common.R"))
source(file.path(root, "summary.R"))
store <- commandArgs(TRUE)[1L]
a <- validation_summary(store, "calibration")
if (is.null(a$selected) || nrow(a$profiles) != nrow(validation_communities("calibration")) ||
    any(a$selected$outcome == "pending")) stop("Finish the calibration profiles and account for every selected order.")
d <- community_reliability(role_rows(a$selected))
write.csv(d, file.path(store, "calibration-decisions-by-order.csv"), row.names = FALSE)
assessable <- split(d, d$key)
assessable <- Filter(function(x) nrow(x) == 3L && all(is.finite(x$recovery_if_unassessed_fail)) &&
  all(x$random_communities > 0) && x$key[1L] != "prediction", assessable)
if (!length(assessable)) {
  stop("No environmental-curve configuration has random evidence in all three order roles.")
}
decisions <- do.call(rbind, lapply(assessable, function(d) data.frame(
  key = d$key[1L], mean_role_median_draws = mean(d$median_draws),
  minimum_recovery = min(d$recovery_if_unassessed_fail))))
decisions$calibration_target_met <- decisions$minimum_recovery >= .90
eligible <- subset(decisions, calibration_target_met)
if (nrow(eligible)) {
  ordering <- order(eligible$mean_role_median_draws, -eligible$minimum_recovery)
} else {
  eligible <- decisions
  ordering <- order(-eligible$minimum_recovery, eligible$mean_role_median_draws)
}
write.csv(decisions, file.path(store, "calibration-decisions.csv"), row.names = FALSE)
frozen <- eligible[ordering[1L], ]
saveRDS(frozen, file.path(store, "frozen.rds"))
print(frozen)
