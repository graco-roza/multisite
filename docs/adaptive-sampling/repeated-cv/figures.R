library(multisite)
library(ggplot2)

args <- commandArgs(trailingOnly = TRUE)
dir <- args[[1L]]
out <- if (length(args) > 1L) args[[2L]] else dir
dir.create(out, recursive = TRUE, showWarnings = FALSE)
paths <- list.files(dir, "^design-[0-9]+[.]rds$", full.names = TRUE)
parts <- lapply(paths, readRDS)
orders <- vapply(parts, function(x) x$orders, integer(1))
design <- parts[[1L]]
design$orders <- orders
design$results <- do.call(c, lapply(parts, "[[", "results"))
design$uncertainty$summary <- do.call(rbind, lapply(parts, function(x) x$uncertainty$summary))
design$uncertainty$selection_summary <- do.call(rbind,
  lapply(parts, function(x) x$uncertainty$selection_summary))

save_figure <- function(name, figure, width, height) {
  ggsave(file.path(out, paste0(name, ".png")), figure, width = width, height = height, dpi = 180)
  ggsave(file.path(out, paste0(name, ".pdf")), figure, width = width, height = height, device = cairo_pdf)
}
save_figure("sampling-design", plot(design), 10, 7.5)
save_figure("sampling-diagnostics", plot(design, type = "diagnostics"), 8, 8.5)

for (k in orders) {
  path <- file.path(dir, paste0("predictions-", k, ".rds"))
  if (!file.exists(path)) next
  cv <- structure(readRDS(path), class = "msgdum_cv")
  save_figure(paste0("observed-order-", k),
              plot(cv, type = "observed", scales = "free", density = TRUE), 10, 4)
}
