#' Draw zeta combinations of observed communities
#'
#' Step 1 of the workflow `st_combinations()` -> `st_model()` -> `st_cv()`. Takes the three tables a study normally comes as (community, predictors, space),
#' draws combinations of `q` observed communities (site-dates), and stores their incidence dissimilarity.
#'
#' @md
#' @param community Data frame, one row per community (site-date): the `site` and `time` columns followed by one column per species, holding presence/absence or abundances (counts).
#'   Values > 0 count as present. `time` must be numeric (e.g. year). Each site-date appears once.
#' @param predictors Optional data frame with `site`, `time` and one column per environmental predictor, matched to the community rows by site and time.
#'   Site-dates missing from it, or with `NA`, are left out of combinations that need that predictor.
#' @param space Optional spatial information, one row per **site** (row names or a `site` column = site names), as a data frame or matrix, or a named list of several such tables.
#'   Whatever is given is used; the package computes nothing from it except distances.
#' @param space.type Character saying what each space table is, one value per table (recycled if one value is given; or named like `space`). Default `"lonlat"`:
#'   * `"lonlat"`: columns `lon`/`lat` (also `longitude`/`latitude`), decimal degrees. Checked on entry: lat within `[-90, 90]` and lon within `[-180, 180]`, else an error (projected or swapped coordinates are caught). Enters as log haversine distance (spread only).
#'   * `"xy"`: two projected coordinate columns. Enters as log Euclidean distance.
#'   * `"distance"`: a site-by-site distance matrix (row and column names = sites). Enters as log distance.
#'   * `"eigenvectors"`: spatial eigenvectors **computed by the user**, one column per vector, broadest scale first: dbMEM (`adespatial::dbmem()`), AEM
#'     (`adespatial::aem()` with `aem.build.binary()`), `vegan::pcnm()`, `spmoran::meigen()`, `adespatial::mem()`. Enters as the mean absolute difference of each
#'     vector among the combined sites (spread only), so the model never treats them as coordinates or predictors.
#'
#'   Space never enters as position. A single unnamed table is called `space`; in `st_model()` formulas tables are referred to as `space(name, k)`.
#' @param response What the model explains: the dissimilarity among the combined communities, as in [ugdm_response()].
#'   * `"total"` (default): Sorensen-type, `1 - shared / mean richness` (presence/absence).
#'   * `"turnover"`: Simpson-type, `1 - shared / min richness` (presence/absence).
#'   * `"nestedness"`: nestedness-resultant (presence/absence).
#'   * `"relative"`: relative-abundance dissimilarity; each community is closed to proportions first, so total abundance and effort drop out.
#'   * `"bray_curtis"`, `"balanced"`, `"gradient"`: raw-count abundance dissimilarity (Bray-Curtis-type, its balanced-variation and abundance-gradient components). They depend on total abundance,
#'     so they need comparable sampling effort among communities.
#'
#'   The abundance responses need counts in `community`. Combinations with an undefined response (for example an empty community) are ignored by the fit.
#' @param q Zeta order (communities per combination). For several orders call the function once per `q`.
#' @param budget Combinations drawn per comparison class (spatial, temporal, mixed).
#' @param lag Optional `c(min, max)` range of time differences allowed between communities of different dates.
#' @param site,time Names of the site and time columns in `community` and `predictors`.
#' @param seed Random seed for the draw.
#' @return An object of class `st_combinations`.
#' @export
#' @examples
#' \dontrun{
#' comm  <- data.frame(site, time, species_matrix)           # one row per site-date
#' pred  <- data.frame(site, time, temperature, footprint)
#' xy    <- data.frame(lon, lat, row.names = site_names)      # one row per site
#' dbmem <- adespatial::dbmem(as.dist(coords_dist(xy, lonlat = TRUE)), silent = TRUE)
#' rownames(dbmem) <- rownames(xy)
#'
#' cb <- st_combinations(comm, pred, space = list(coords = xy, dbmem = dbmem),
#'                       space.type = c(coords = "lonlat", dbmem = "eigenvectors"), q = 2)
#' st_model(~ ., cb)                             # all predictors (position + spread) and both space tables
#' st_model(~ . + space(dbmem, k = 5), cb)       # only dbMEM for space
#' }
st_combinations <- function(community, predictors = NULL, space = NULL, space.type = "lonlat", response = c("total", "turnover", "nestedness", "relative", "bray_curtis", "balanced", "gradient"), q = 2L, budget = 300L, lag = NULL,
                            site = "site", time = "time", seed = 8L) {
  response <- match.arg(response)
  stopifnot(is.data.frame(community), all(c(site, time) %in% names(community)))
  rec <- data.frame(site = as.character(community[[site]]), time = community[[time]], available = 1L)
  X <- as.matrix(community[, setdiff(names(community), c(site, time)), drop = FALSE]); if (!is.numeric(X)) stop("Species columns must be numeric.")
  if (anyNA(X) || any(X < 0)) stop("Species columns must be non-negative with no missing values.")
  keep <- rowSums(X) > 0; if (!all(keep)) { warning(sum(!keep), " empty communities dropped."); rec <- rec[keep, ]; X <- X[keep, , drop = FALSE] }
  abund <- response %in% c("relative", "bray_curtis", "balanced", "gradient")
  if (abund && all(X %in% 0:1)) warning("The community table holds only 0/1 values; abundance responses are computed as if each present species had abundance 1.")
  A <- if (abund) X; X <- (X > 0) * 1L
  E <- NULL
  if (!is.null(predictors)) {
    stopifnot(is.data.frame(predictors), all(c(site, time) %in% names(predictors)))
    m <- match(paste(rec$site, rec$time), paste(predictors[[site]], predictors[[time]]))
    if (all(is.na(m))) stop("No site-dates of `community` found in `predictors`.")
    E <- as.matrix(predictors[m, setdiff(names(predictors), c(site, time)), drop = FALSE]); rownames(E) <- NULL
  }
  p <- .zst_input(rec, incidence = X, abundance = A, env = E); if (is.null(E)) p$env <- matrix(numeric(), nrow(p$x), 0L)
  p$effort <- rep(1, nrow(p$x)); p$richness <- rowSums(X)
  comb <- .zst_combinations(p, q, budget, obs = seq_len(nrow(p$x)), lag = lag, seed = seed)
  r <- ugdm_response(if (abund) A else X, comb$idx, response); y <- ifelse(r$keep, r$y, NA_real_)
  structure(list(p = p, idx = comb$idx, class = comb$class, y = y, natural = setNames(comb$counts$natural_weight, comb$counts$class), response = response,
                 counts = comb$counts, q = as.integer(q),
                 space = .st_space_check(space, space.type, p$sites), call = match.call()), class = "st_combinations")
}

# Validate the space tables and align each to the sites of the study. Returns a named list of list(type, x) where x is a numeric matrix (sites x columns) or a distance matrix.
.st_space_check <- function(space, type, sites) {
  if (is.null(space)) return(list())
  if (is.data.frame(space) || is.matrix(space)) space <- list(space = space)
  if (!is.list(space) || is.null(names(space)) || any(names(space) == "") || anyDuplicated(names(space))) stop("`space` must be a table or a named list of tables.")
  if (any(names(space) %in% c("none"))) stop("`none` is a reserved name.")
  if (is.null(type)) type <- "lonlat"
  if (length(type) == 1L && is.null(names(type))) type <- setNames(rep(type, length(space)), names(space))
  if (is.null(names(type)) && length(type) == length(space)) names(type) <- names(space)
  if (!setequal(names(type), names(space))) stop("`space.type` must have one value per space table.")
  ok <- c("lonlat", "xy", "distance", "eigenvectors"); if (!all(type %in% ok)) stop("space.type must be one of: ", paste(ok, collapse = ", "))
  lapply(setNames(names(space), names(space)), function(nm) {
    s <- space[[nm]]; ty <- type[[nm]]
    if (is.data.frame(s) && "site" %in% names(s)) { rownames(s) <- as.character(s$site); s$site <- NULL }
    V <- as.matrix(s); if (!is.numeric(V) || any(!is.finite(V))) stop("`", nm, "` must be a finite numeric table.")
    if (is.null(rownames(V))) stop("`", nm, "` needs row names (or a `site` column) with the site names.")
    miss <- setdiff(sites, rownames(V)); if (length(miss)) stop("`", nm, "` has no rows for sites: ", paste(utils::head(miss, 5), collapse = ", "))
    if (ty == "distance") {
      if (is.null(colnames(V)) || !all(sites %in% colnames(V))) stop("`", nm, "` is a distance matrix: it needs column names equal to the site names.")
      V <- V[sites, sites, drop = FALSE]
    } else {
      V <- V[sites, , drop = FALSE]
      if (ty == "lonlat") {
        cn <- tolower(colnames(V)); lon <- match(TRUE, cn %in% c("lon", "long", "longitude")); lat <- match(TRUE, cn %in% c("lat", "latitude"))
        if (is.na(lon) || is.na(lat)) stop("`", nm, "` is read as lonlat (the default space.type) but has no lon and lat columns (found: ", paste(colnames(V), collapse = ", "),
                                           "). Name the columns lon and lat, or set space.type to \"xy\", \"distance\" or \"eigenvectors\".")
        V <- V[, c(lat, lon), drop = FALSE]; colnames(V) <- c("lat", "lon")
        if (any(abs(V[, "lat"]) > 90) || any(abs(V[, "lon"]) > 180))
          stop("`", nm, "` is not valid lonlat: lat must be within [-90, 90] and lon within [-180, 180] (decimal degrees). If these are projected coordinates use space.type = \"xy\"; if lat and lon are swapped, swap the column names.")
        if (all(V[, "lon"] == V[1, "lon"]) && all(V[, "lat"] == V[1, "lat"])) stop("`", nm, "`: all sites have the same coordinates.")
        if (max(abs(V)) < 1e-3) stop("`", nm, "`: coordinates are all ~0; check the table.")
      } else if (ty == "xy") { if (ncol(V) != 2L) stop("`", nm, "` of type xy needs two columns.") }
      else {
        if (any(tolower(colnames(V)) %in% c("lon", "lat", "longitude", "latitude"))) warning("`", nm, "` has lon/lat columns but space.type is eigenvectors; did you mean \"lonlat\"?")
        colnames(V) <- paste0(nm, seq_len(ncol(V)))
      }
    }
    list(type = ty, x = V)
  })
}
#' @rdname st_combinations
#' @param x An `st_combinations` object.
#' @param ... Unused.
#' @export
print.st_combinations <- function(x, ...) {
  cat("st_combinations: q =", x$q, "| response =", x$response, "|", nrow(x$p$x), "communities,", length(x$p$sites), "sites,", ncol(x$p$env), "predictors |", nrow(x$idx), "combinations",
      if (length(x$space)) paste0("| space: ", paste0(names(x$space), " (", vapply(x$space, `[[`, "", "type"), ")", collapse = ", ")), "\n"); print(table(x$class)); invisible(x)
}
