# Package the manuscript's primary EPA macroinvertebrate pool from its
# processed workbooks. Run from the package root with readxl installed.
# Rscript data-raw/epa_lakes.R /path/to/LUSBM_2.xlsx /path/to/LUSZP_2.xlsx
# Source workflow: d76c69b:docs/fig6_eutrophication/01_prep.R and
# 181b48b:docs/final_empirical_analysis/00_data.R.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply the processed LUSBM_2 and LUSZP_2 workbooks.")

read_pool <- function(path) {
  taxa <- readxl::read_excel(path, "species")
  chemistry <- readxl::read_excel(path, "environment")
  location <- readxl::read_excel(path, "coordinates")
  id <- as.character(taxa[[1L]])
  stopifnot(!anyDuplicated(chemistry[[1L]]), !anyDuplicated(location[[1L]]))
  counts <- as.matrix(taxa[-1L])
  storage.mode(counts) <- "double"
  counts[is.na(counts)] <- 0
  rownames(counts) <- id
  environment <- as.data.frame(chemistry[match(id, chemistry[[1L]]), c("TP", "TN", "Chla")])
  coordinates <- as.data.frame(location[match(id, location[[1L]]), c("X", "Y")])
  names(coordinates) <- c("longitude", "latitude")
  keep <- complete.cases(environment, coordinates) &
    environment$TP > 0 & environment$TN > 0 & environment$Chla > 0 &
    rowSums(counts) > 0 & !duplicated(id)
  environment <- environment[keep, , drop = FALSE]
  coordinates <- coordinates[keep, , drop = FALSE]
  rownames(environment) <- rownames(coordinates) <- id[keep]
  list(community = counts[keep, , drop = FALSE], environment = environment,
       coordinates = coordinates)
}

benthos <- read_pool(args[1L])
zooplankton <- read_pool(args[2L])
ids <- intersect(rownames(benthos$community), rownames(zooplankton$community))
community <- benthos$community[ids, , drop = FALSE]
community <- community[, colSums(community > 0) > 0, drop = FALSE]
environment <- benthos$environment[ids, , drop = FALSE]
coordinates <- benthos$coordinates[ids, , drop = FALSE]
stopifnot(identical(dim(community), c(1077L, 558L)),
          identical(environment, zooplankton$environment[ids, , drop = FALSE]),
          identical(coordinates, zooplankton$coordinates[ids, , drop = FALSE]))
epa_lakes <- list(community = community, environment = environment,
                 coordinates = coordinates)
save(epa_lakes, file = "data/epa_lakes.rda", compress = "xz", version = 2L)
