# Observed site-year communities for the Finnish fixed-route survey. Surveys with no record are not in the panel, so they are never absences.
# Predictors are fixed in advance (PREDECLARED.md): breeding-season temperature and rainfall, forest and wetland cover, built surface (crop cover has 97% zeros and is excluded before any model is fitted).
st9_predictors <- c("temp_breed", "prec_breed", "forest", "wetland", "built")
st9_panel <- function(dir = birds9, root = root9, radius = NULL, climate = Sys.getenv("ST9_CLIMATE", "era5")) {
  sv <- data.table::fread(file.path(dir, "Finnish_fixed_routes_20261124_Caio.csv"))
  ob <- data.table::fread(file.path(dir, "Finnish_fixed_routes_observations_20261124_Caio.csv"))
  ee <- data.table::fread(file.path(root, "data/finland_ee_predictors.csv.gz")); gh <- data.table::fread(file.path(root, "data/finland_ghsl_epochs.csv.gz"))
  xy <- data.table::fread(file.path(root, "data/finland_route_centroids.csv"))
  # The survey table has one row per route-year. Two route-years are repeated: the first row is kept.
  sv[, date := as.Date(sprintf("%d-%02d-%02d", year, month, day))]; dup <- sv[duplicated(paste(routeId, year)), .(routeId, year)]
  sv <- sv[!duplicated(paste(routeId, year))]
  # Events with no record of any bird are observed empty communities. Events without a survey row are impossible here.
  ev <- unique(ob[, .(eventId, routeId, year)])
  sv_ids <- sv[, .(routeId, year, vakio, linelength, date, startHour, startMinute, endHour, endMinute)]
  ev <- merge(ev, sv_ids, by = c("routeId", "year"))[!duplicated(paste(routeId, year))]
  ob <- ob[eventId %in% ev$eventId]; ob[, n := innerCount + outerCount]
  taxa <- sort(unique(ob$scientificName)); keys <- ev$eventId
  a <- matrix(0, length(keys), length(taxa), dimnames = list(NULL, taxa)); i <- ob[n > 0]
  a[cbind(match(i$eventId, keys), match(i$scientificName, taxa))] <- i$n
  built <- mapply(function(v, y) { d <- gh[vakio == v][order(epoch)]; if (!nrow(d)) NA_real_ else approx(d$epoch, d$built_m2, y, rule = 2)$y }, ev$vakio, ev$year)
  env <- merge(ev[, .(eventId, vakio, year)], ee, by = c("vakio", "year"), all.x = TRUE, sort = FALSE)[match(keys, eventId)]
  E <- cbind(temp_breed = env$temp_breed, prec_breed = log1p(env$prec_breed), forest = env$forest, crop = env$crop, wetland = env$wetland, built = log1p(built))[, c("temp_breed", "prec_breed", "forest", "wetland", "built")]
  if (climate == "fmi") {
    # FMI 1 km daily grid: breeding-season mean temperature and total rainfall in a 3 km circle (scripts 00c, 00d).
    f <- data.table::fread(file.path(root, "data/finland_fmi_breeding.csv.gz")); k <- match(paste(ev$vakio, ev$year), paste(f$vakio, f$year))
    E[, "temp_breed"] <- f$temp_fmi[k]; E[, "prec_breed"] <- log1p(f$rain_fmi[k])
  }
  if (!is.null(radius)) {
    # Land cover from the multi-radius MODIS table replaces forest and wetland and adds water. Eligibility is common to all radii.
    mod <- data.table::fread(file.path(root, "data/finland_modis_radii.csv.gz"))
    # The 2025 and 2026 MODIS maps are incomplete for 95 routes. Their last valid year is carried forward instead of dropping the surveys.
    data.table::setorder(mod, radius_m, vakio, year); cols <- c("forest", "open", "wetland", "crop", "urban", "water", "barren")
    mod[, (cols) := lapply(.SD, function(x) { ok <- is.finite(x); if (!any(ok)) return(x); x[cumsum(ok) > 0 & !ok] <- NA_real_; i <- cummax(seq_along(x) * ok); x[i > 0] <- x[i[i > 0]]; x }), by = .(radius_m, vakio), .SDcols = cols]
    allr <- mod[, .(n = sum(is.finite(forest))), .(vakio, year)]
    m <- mod[radius_m == radius][match(paste(ev$vakio, ev$year), paste(vakio, year))]
    E <- cbind(E[, c("temp_breed", "prec_breed", "built")], forest = m$forest, wetland = m$wetland, water = m$water)[, c("temp_breed", "prec_breed", "forest", "wetland", "water", "built")]
    common <- allr[match(paste(ev$vakio, ev$year), paste(vakio, year)), n] == 4L; E[!common, ] <- NA
  }
  list(events = ev, matrix = a, env = E, coords = xy, duplicated = dup, raw_env = env, observations = ob)
}
st9_input <- function(b, eligible = complete.cases(b$env)) {
  ev <- b$events[eligible]; site <- ev$routeId
  p <- st5_input(data.frame(site = site, time = ev$year), abundance = b$matrix[eligible, , drop = FALSE], env = b$env[eligible, ])
  xy <- as.matrix(b$coords[match(ev$vakio, b$coords$vakio), .(lat, lon)]); rownames(xy) <- site
  xy <- xy[!duplicated(site), , drop = FALSE]; colnames(xy) <- c("latitude", "longitude")
  list(p = p, coords = xy, events = ev)
}
