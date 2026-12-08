# Usage: Rscript development/check-frozen-results.R /path/to/old-lib [/path/to/new-lib]
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 1:2)
.libPaths(c(args, .libPaths()))
source("tests/testthat/helper-frozen-results.R")
before <- frozen_results("zetaGDUM")
after <- frozen_results("multisite")
checks <- lapply(names(before), function(name) {
  result <- all.equal(before[[name]], after[[name]], tolerance = 1e-10)
  data.frame(result = name, status = if (isTRUE(result)) "PASS" else paste(result, collapse = "; "))
})
report <- do.call(rbind, checks)
print(report, row.names = FALSE)
stopifnot(all(report$status == "PASS"))
