#!/bin/sh
# Run from the repository root with the directory holding all dataset runs.
set -eu
root=$1
destination=docs/predictive-benchmark/results/complete
Rscript docs/predictive-benchmark/verify-complete.R "$root"
Rscript docs/predictive-benchmark/report.R "$root" "$destination"
Rscript - "$root" "$destination" <<'RS'
args <- commandArgs(trailingOnly = TRUE)
for (dataset in c("dune", "southwest", "ausplots", "epa")) {
  x <- readRDS(file.path(args[[1L]], dataset, paste0(dataset, "-manifest.rds")))
  writeLines(capture.output(print(x$session)), file.path(args[[2L]], paste0(dataset, "-session.txt")))
  sets <- do.call(rbind, lapply(seq_along(x$parts), function(i) {
    p <- x$parts[[i]]
    rbind(data.frame(split = i, site = x$sites[p$train], partition = "training"),
          data.frame(split = i, site = x$sites[p$validation], partition = "validation"))
  }))
  write.csv(sets, file.path(args[[2L]], paste0(dataset, "-site-splits.csv")), row.names = FALSE)
}
RS
