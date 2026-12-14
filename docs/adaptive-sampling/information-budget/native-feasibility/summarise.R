# Rscript summarise.R FIT_MEMORY_CSV OUTPUT
args <- commandArgs(TRUE)
d <- read.csv(args[1L])
baseline <- subset(d, sampling == "baseline", select = c(sites, predictors, replicate, peak_rss_bytes))
names(baseline)[4L] <- "baseline_peak_bytes"
x <- merge(subset(d, sampling != "baseline"), baseline, by = c("sites", "predictors", "replicate"))
# Selected buffers known to exist together in the fit. This omits temporaries,
# R allocation overhead, responses to memory pressure and allocator retention.
x$payload_lower_bytes <- with(x, actual_sets * (4 * order + 24) +
  ifelse(compact, 8 * predictors * (3 * choose(sites, 2) + sites),
         8 * actual_sets * (4 * predictors + 1)))
mib <- 2^20
x$baseline_MiB <- x$baseline_peak_bytes / mib
x$payload_lower_MiB <- x$payload_lower_bytes / mib
x$peak_MiB <- x$peak_rss_bytes / mib
x$peak_minus_baseline_MiB <- (x$peak_rss_bytes - x$baseline_peak_bytes) / mib
d <- aggregate(cbind(fit_seconds, payload_lower_MiB, baseline_MiB, peak_MiB, peak_minus_baseline_MiB) ~
                 sites + predictors + order + actual_sets + sampling + compact,
               x, median)
write.csv(d, args[2L], row.names = FALSE)
print(d, digits = 4, row.names = FALSE)
