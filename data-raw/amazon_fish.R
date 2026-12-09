# Recreate the tutorial data from Soares et al. (2026), CC BY 4.0.
# Rscript data-raw/amazon_fish.R /path/to/zenodo-tables
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
read_table <- function(file) {
  read.csv(file.path(args[[1]], file), row.names = "site_id", check.names = FALSE)
}

community <- as.matrix(read_table("community_wide.csv"))
# Retain aligned site IDs and use descriptive names for two habitat variables.
habitat <- read_table("environment.csv")[rownames(community), , drop = FALSE]
location <- read_table("coordinates.csv")[rownames(community), , drop = FALSE]
environment <- habitat[c("Organic matter (%)", "Coarse litter (%)")]
names(environment) <- c("Organic matter", "Coarse litter")
coordinates <- location[c("longitude", "latitude")]
stopifnot(!anyNA(community), !anyNA(environment), !anyNA(coordinates),
          all(rowSums(community) > 0), identical(rownames(community), rownames(environment)))
amazon_fish <- list(community = community, environment = environment,
                    coordinates = coordinates, basin = setNames(location$basin, rownames(location)))
save(amazon_fish, file = "data/amazon_fish.rda", compress = "xz", version = 2)
