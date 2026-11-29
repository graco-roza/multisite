source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R")
root9 <- "docs/experimental/spatiotemporal/phase9_bird_monitoring"
for (f in Sys.glob(file.path(root9, "R/*.R"))) source(f)
write9 <- function(x, name, raw = FALSE) {
  d <- file.path(root9, if (raw) "raw" else "results"); dir.create(d, showWarnings = FALSE)
  data.table::fwrite(x, file.path(d, paste0(name, ".csv")), na = "NA")
}
read9 <- function(name, raw = FALSE) as.data.frame(data.table::fread(file.path(root9, if (raw) "raw" else "results", paste0(name, ".csv"))))
# The bird counts are supplied by the survey coordinators and are not redistributed. Point ST9_BIRDS to their folder.
birds9 <- Sys.getenv("ST9_BIRDS", "/Users/graco-roza/Downloads")
