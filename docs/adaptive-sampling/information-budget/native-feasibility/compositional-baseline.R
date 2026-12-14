# Rscript compositional-baseline.R INDEPENDENT_VALIDATION_CHECKPOINTS OUTPUT
args <- commandArgs(TRUE)
paths <- list.files(file.path(args[1L], "profiles"), "^calibration-.*[.]rds$", full.names = TRUE)
stopifnot(length(paths) > 0L)
profile <- lapply(paths, readRDS)
archive <- lapply(profile, function(a) {
  d <- a$selection$profile
  chosen <- a$selection$orders
  maximum <- a$selection$maximum
  k <- seq.int(2L, a$case$sites)
  status <- rep("outside_structural_range", length(k))
  status[k == a$case$sites] <- "single_population_group"
  if (is.null(d)) {
    if (!is.null(a$selection$error)) status[] <- "diagnostic_error"
  } else {
    reason <- with(d, ifelse(
      unsupported_predictors > 0L, "unsupported_predictor", ifelse(
      response_variance == 0 & variance_method != "sampled", "structural_zero_variance", ifelse(
      sharing_probability <= 0, "no_sharing_observed", ifelse(
      !is.finite(response_variance) | !is.finite(variance_se) |
        response_variance <= 2 * variance_se, "insufficient_response_variation", ifelse(
      !is.finite(design_condition) | design_rank != design_columns, "rank_deficient",
      "informative"
    ))))))
    reason[is.na(reason)] <- "unresolved_information"
    stopifnot(identical(which(reason == "informative"), which(d$informative)))
    reason[d$order %in% chosen] <- "selected_by_analytical_screen"
    status[match(d$order, k)] <- reason
  }
  data.frame(community = a$case$community_id, scenario = a$case$scenario,
             order = k, original_maximum = maximum, analytical_status = status)
})
all <- do.call(rbind, archive)
dir.create(args[2L], showWarnings = FALSE, recursive = TRUE)
maxima <- unique(all[c("community", "scenario", "original_maximum")])
counts <- aggregate(rep(1L, nrow(all)), all[c("order", "analytical_status")], sum)
names(counts)[3L] <- "communities"
counts <- counts[order(counts$order, counts$analytical_status), ]
write.csv(maxima, file.path(args[2L], "original-analytical-maxima.csv"), row.names = FALSE)
write.csv(counts, file.path(args[2L], "original-analytical-order-counts.csv"), row.names = FALSE)
message(nrow(maxima), " original calibration profiles archived.")
