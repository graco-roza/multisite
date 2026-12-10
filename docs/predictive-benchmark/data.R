benchmark_data <- function(name, cache) {
  data <- new.env()
  if (name == "epa") {
    utils::data("epa_lakes", package = "multisite", envir = data)
    x <- data$epa_lakes
    x$region <- x$environment$ecoregion
    x$environment$ecoregion <- NULL
    positive <- c("TP", "TN", "Chla", "conductivity", "DOC", "colour", "turbidity",
                  "lake_area", "lake_depth", "watershed_area")
    for (j in positive) x$environment[[j]] <- log1p(x$environment[[j]])
    x$environment$ANC <- asinh(x$environment$ANC / 100)
    x$environment$elevation <- asinh(x$environment$elevation / 100)
    x$type <- "abundance"
  } else if (name == "southwest") {
    utils::data("southwest", package = "gdm", envir = data)
    long <- data$southwest
    predictors <- c("awcA", "phTotal", "sandA", "shcA", "solumDepth", "bio5",
                    "bio6", "bio15", "bio18", "bio19")
    fields <- c("site", "Long", "Lat", predictors)
    env <- unique(long[fields])
    community <- unclass(1L * (stats::xtabs(~ site + species, long) > 0))
    stopifnot(!anyDuplicated(env$site), setequal(as.character(env$site), rownames(community)))
    env <- env[match(rownames(community), env$site), ]
    stopifnot(identical(as.character(env$site), rownames(community)))
    rownames(env) <- rownames(community)
    x <- list(community = community, environment = env[predictors],
      coordinates = env[c("Long", "Lat")], type = "incidence")
  } else if (name == "dune") {
    utils::data(list = c("dune", "dune.env"), package = "vegan", envir = data)
    env <- data$dune.env
    x <- list(community = as.matrix(data$dune),
      environment = data.frame(A1 = env$A1, Moisture = as.numeric(as.character(env$Moisture)),
        Manure = as.numeric(as.character(env$Manure)), row.names = rownames(env)),
      type = "abundance")
  } else if (name == "ausplots") {
    x <- ausplots_data(cache)
  } else stop("Unknown dataset: ", name)
  stopifnot(is.matrix(x$community), all(rowSums(x$community) > 0),
    !anyDuplicated(rownames(x$community)),
    identical(rownames(x$community), rownames(x$environment)),
    is.null(x$coordinates) || identical(rownames(x$community), rownames(x$coordinates)))
  x
}

ausplots_data <- function(cache) {
  folder <- file.path(cache, "tern")
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  get_table <- function(name, sha256) {
    file <- file.path(folder, name)
    if (!file.exists(file)) {
      url <- paste0("https://shared.tern.org.au/attachment/f94d3dd5-2e19-4bde-8393-352557c3ba96/", name)
      utils::download.file(url, file, mode = "wb")
    }
    if (!identical(digest::digest(file, algo = "sha256", file = TRUE), sha256)) {
      stop("Unexpected AusPlots source hash for ", name)
    }
    utils::read.csv(file, check.names = FALSE)
  }
  cover <- get_table("AusPlots_percent_cover_matrix.csv",
    "c8c596535a987fcf0ee69a139575a2be6b62e4c28c0af6734be9f2931c428836")
  sites <- get_table("AusPlots_sites_enviro_stats_table.csv",
    "cecb2c4a108626a8f55184c394fdaa758e59806d07d4d607d088a611900faf5c")
  ausplots_align(cover, sites)
}

make_recipe <- function(environment, train, minimum_unique = 4L) {
  original <- environment[train, , drop = FALSE]
  usable <- vapply(original, function(z) length(unique(z[is.finite(z)])) >= minimum_unique, TRUE)
  if (!any(usable)) stop("No eligible predictors in training partition")
  medians <- vapply(original[usable], function(z) stats::median(z[is.finite(z)]), 0.0)
  clean <- environment[names(medians)]
  for (j in names(medians)) clean[[j]][!is.finite(clean[[j]])] <- medians[[j]]
  list(values = clean, medians = medians, excluded = names(original)[!usable])
}

make_splits <- function(n, repeats = 30L, seed = 120123L) {
  withr::with_seed(seed, lapply(seq_len(repeats), function(i) {
    val <- sort(sample.int(n, round(n * .30)))
    list(train = setdiff(seq_len(n), val), validation = val)
  }))
}

get_response <- function(x, idx, type) {
  if (type == "abundance") {
    return(multisite::msgdum_component_response(x, idx)[, c("total", "occupancy", "heterogeneity")])
  }
  result <- multisite::msgdum_response(x, idx, "total")
  stopifnot(all(result$keep))
  cbind(total = result$y)
}

ausplots_align <- function(cover, sites) {
  stopifnot(!anyDuplicated(cover[[1L]]), !anyDuplicated(sites[[1L]]),
            setequal(cover[[1L]], sites[[1L]]))
  sites <- sites[match(cover[[1L]], sites[[1L]]), , drop = FALSE]
  stopifnot(identical(cover[[1L]], sites[[1L]]))
  # A second survey of a physical plot must not cross a site split.
  plot_id <- sub("-[^-]+$", "", cover[[1L]])
  keep <- !duplicated(plot_id) & rowSums(cover[-1L]) > 0
  y <- as.matrix(cover[keep, -1L, drop = FALSE])
  y <- y[, colSums(y) > 0, drop = FALSE]
  names(sites) <- trimws(names(sites))
  env <- sites[keep, c("Precipitation Seasonality", "MAP", "MAT",
    "Mean Maximum Temperature Warmest Month", "PerSoilP", "PerSoilN", "Soil Depth",
    "perSoil WHC", "perSand", "Topographic relief")]
  names(env) <- make.names(names(env))
  xy <- sites[keep, c("Longitude", "Latitude")]
  rownames(y) <- rownames(env) <- rownames(xy) <- plot_id[keep]
  list(community = y, environment = env, coordinates = xy, type = "abundance")
}
