# Finnish fixed-route bird survey (2007-2026): turnover/nestedness, loss/gain, Tatsumi parts vs climate, land cover, built surface.
# Inputs are read from ST7_FIN (a folder with the two CSVs and ee_routes*.csv). Interpolation only; random site and date blocks.
source("docs/experimental/spatiotemporal/phase7_dynamic_components/scripts/common.R")
library(data.table); fin <- Sys.getenv("ST7_FIN"); dl <- Sys.getenv("ST7_BIRDS", "/Users/graco-roza/Downloads")
sv <- data.table::fread(file.path(dl, "Finnish_fixed_routes_20261124_Caio.csv")); ob <- data.table::fread(file.path(dl, "Finnish_fixed_routes_observations_20261124_Caio.csv"))
ee <- data.table::fread(file.path(fin, "ee_routes.csv")); gh <- data.table::fread(file.path(fin, "ee_routes_ghsl.csv"))
# One survey per route and year (two route-years are duplicated; the first event is kept).
ev <- unique(ob[, .(eventId, routeId, year)])[!duplicated(paste(routeId, year))]; ob <- ob[eventId %in% ev$eventId]
ob[, n := innerCount + outerCount]; ob <- ob[n > 0]
keep <- ob[, .(d = uniqueN(eventId)), scientificName][d >= 10, scientificName]; ob <- ob[scientificName %in% keep]
sp <- sort(unique(ob$scientificName)); ids <- unique(ob$eventId)
ev <- merge(data.table::data.table(eventId = ids), ev, by = "eventId", sort = FALSE); ev <- merge(ev, unique(sv[, .(routeId, vakio)]), by = "routeId", sort = FALSE)[match(ids, eventId)]
x <- matrix(0, length(ids), length(sp), dimnames = list(NULL, sp)); x[cbind(match(ob$eventId, ids), match(ob$scientificName, sp))] <- ob$n
# Built surface and population are interpolated linearly between five-year epochs.
g <- gh[, .(built = built_m2, pop = pop), .(vakio, epoch)]
interp <- function(vk, yr, col) mapply(function(a, b) { d <- g[vakio == a][order(epoch)]; if (!nrow(d)) NA_real_ else approx(d$epoch, d[[col]], b, rule = 2)$y }, vk, yr)
env <- merge(ev[, .(eventId, vakio, year)], ee, by = c("vakio", "year"), all.x = TRUE, sort = FALSE)[match(ev$eventId, eventId)]
E <- cbind(temp_breed = env$temp_breed, prec_breed = log1p(env$prec_breed), forest = env$forest, crop = env$crop, wetland = env$wetland, built = log1p(interp(ev$vakio, ev$year, "built")))
ok <- complete.cases(E); cat("surveys", length(ids), "complete", sum(ok), "species", length(sp), "routes", data.table::uniqueN(ev$routeId[ok]), "\n")
p <- st5_input(data.frame(site = ev$routeId[ok], time = ev$year[ok]), abundance = x[ok, , drop = FALSE], env = E[ok, ]); set.seed(11)
s <- unique(p$records$site); blocks <- setNames(sample(rep(1:4, length.out = length(s))), s)
tasks <- expand.grid(part = c("spatial", "temporal", "four", "cross"), method = c("spatial", "temporal"), stringsAsFactors = FALSE)
res <- run_tasks(nrow(tasks), function(i) { k <- tasks[i, ]; type <- if (k$part %in% c("four", "cross")) "spatiotemporal" else k$part
  fam <- c(spatial = "simplex", temporal = "simplex", four = "poisson", cross = "ridge")[[k$part]]; z <- st7_data(p, type, 128L, lag = 1); y <- .st7_target(z, fam); okk <- complete.cases(y)
  v <- st7_validate(p, z, fam, k$method, blocks); key <- data.frame(k)
  list(summary = data.frame(key, response = colnames(y), rows = nrow(y), defined = sum(okk), mean = colMeans(y[okk, , drop = FALSE]), row.names = NULL),
       importance = if (length(v$folds)) data.frame(key, folds = length(v$folds), st7_importance(v), row.names = NULL)) })
for (n in c("summary", "importance")) save7(bind_rows(lapply(res, `[[`, n)), paste0("finland_", n))
