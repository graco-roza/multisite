# Package the existing manuscript matrix. No census processing or download.
# Rscript data-raw/bci_1985.R /path/to/paper_mee/bci/out/bci_matrices.rds
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply the processed bci_matrices.rds.")
processed <- readRDS(args[[1L]])
community <- processed$mat[["1985_tree"]]
sites <- rownames(community)
stopifnot(identical(dim(community), c(1250L, 307L)), sum(community) == 242062,
          !anyDuplicated(sites), all(grepl("^x[0-9]{3}_y[0-9]{3}$", sites)))

# The row IDs encode the census's regular grid. Convert cell indices to
# centres in plot-local metres and check against the archived grid origins.
coordinates <- cbind(x = 20 * as.integer(substr(sites, 2L, 4L)) - 10,
                     y = 20 * as.integer(substr(sites, 7L, 9L)) - 10)
rownames(coordinates) <- sites
grid <- processed$habitat[match(sites, processed$habitat$quad), ]
stopifnot(identical(sites, grid$quad), all(coordinates[, "x"] == grid$x + 10),
          all(coordinates[, "y"] == grid$y + 10))

# Fixed labels from the manuscript's figure4_local_redesign.R.
focal_sites <- c(Q1 = "x005_y024", Q2 = "x014_y012")
stopifnot(identical(unname(rowSums(community[focal_sites, ] > 0)), c(73, 28)))
bci_1985 <- list(community = community, coordinates = coordinates, focal_sites = focal_sites)
save(bci_1985, file = "data/bci_1985.rda", compress = "xz", version = 2L)
