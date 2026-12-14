align <- function(x, e, c, type) {
  stopifnot(identical(rownames(x), rownames(e)), identical(rownames(e), rownames(c)))
  keep <- rowSums(x) > 0 & rowSums(!is.finite(as.matrix(e))) == 0L &
    rowSums(!is.finite(as.matrix(c))) == 0L
  list(community = x[keep, colSums(x[keep, , drop = FALSE]) > 0, drop = FALSE],
       environment = e[keep, , drop = FALSE], coordinates = c[keep, , drop = FALSE], type = type)
}
lakes <- function() {
  data(epa_lakes, package = "multisite", envir = environment())
  a <- epa_lakes$environment
  e <- data.frame(TP = log10(a$TP), TN = log10(a$TN), pH = a$pH,
    conductivity = log10(a$conductivity), DOC = log1p(a$DOC),
    lake_area = log10(a$lake_area), air_temperature = a$air_temperature,
    agriculture = log1p(a$agriculture), row.names = rownames(a))
  align(epa_lakes$community, e, epa_lakes$coordinates, "abundance")
}
southwest_plants <- function() {
  data(southwest, package = "gdm", envir = environment())
  x <- 1L * (xtabs(~ site + species, southwest) > 0)
  a <- southwest[match(rownames(x), southwest$site), ]
  stopifnot(identical(as.character(a$site), rownames(x)))
  rownames(a) <- rownames(x)
  align(x, a[c("awcA", "phTotal", "sandA", "shcA", "solumDepth", "bio5",
              "bio6", "bio15", "bio18", "bio19")], a[c("Long", "Lat")], "incidence")
}
ausplots <- function(path) {
  read <- function(name) read.csv(file.path(path, name), row.names = 1L, check.names = FALSE)
  x <- as.matrix(read("AusPlots_percent_cover_matrix.csv"))
  e <- read("AusPlots_sites_enviro_stats_table.csv")
  stopifnot(!anyDuplicated(rownames(x)), all(rownames(x) %in% rownames(e)))
  e <- e[rownames(x), ]
  variables <- c("Precipitation Seasonality", "MAP", "MAT", "Mean Maximum Temperature Warmest Month",
                 "PerSoilP", "PerSoilN", "Soil Depth", "perSoil WHC ", "perSand", "Topographic relief")
  align(x, e[variables], e[c("Longitude", "Latitude")], "abundance")
}
