args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
out <- args[1L]
cores <- as.integer(args[2L])
dir.create(out, recursive = TRUE, showWarnings = FALSE)
library(multisite)
data(epa_lakes)

elapsed <- system.time({
  design <- msgdum_sampling(log10(epa_lakes$environment[c("TP", "TN", "Chla")]), order = c(2, 3, 5, 8),
                            repeats = 30L, cores = cores, seed = 123)
})
u <- design$uncertainty
stopifnot(nrow(u$selection) == 120L, length(unique(u$history$order)) == 4L,
          all(is.finite(u$summary$mean)))
write_output <- function(x, name) {
  write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE, na = "")
}
write_output(u$history, "history")
write_output(u$summary, "curves")
write_output(u$selection, "selection")
write_output(u$selection_summary, "selected-budgets")
write_output(as.data.frame(summary(design)), "primary-sampling")
write_output(data.frame(cores = cores, repeats = u$repeats, elapsed_seconds = elapsed[["elapsed"]]),
             "runtime")
writeLines(c(capture.output(sessionInfo())), file.path(out, "session-info.txt"))
# Save the data needed by plot() without keeping the fitted combination matrices.
saveRDS(design[c("uncertainty", "target", "tolerance")], file.path(out, "plot-input.rds"))
