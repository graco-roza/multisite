args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
out <- args[1L]
library(multisite)
input <- structure(readRDS(file.path(out, "plot-input.rds")), class = "multisite_sampling")
ggplot2::ggsave(file.path(out, "epa-uncertainty.png"), plot(input),
                width = 8, height = 8, dpi = 180, bg = "white")
