# Change models for every eligible metacommunity (TREAM programme or BioTIME study), each analysed on its own with the package's existing workflow:
#   st_transitions() -> st_decompose() (gross homogenisation H, gross differentiation F, net N, gross A, compensation C)
#   st_change_model(~ temperature_max + precipitation + agriculture_cover + urban_cover) -> st_contributions() (signed contribution of each driver to H, F and N, and how much they cancel:
#   K_within a driver, K_between drivers, K_total, as amounts and as shares of the gross environmental contribution G_env).
# Occupancy gradient: zeta orders q = 2, 3 and 4 (higher orders weight widespread species). Numerical dominance: incidence and relative abundance (relative only where abundances exist).
# All pairs of sampled years (the lag is a nuisance term in the model), at most BUDGET site combinations per pair of years, in sample, no tests, nulls or cross-validation.
# Every fit is checkpointed in prepared/models/, so an interrupted run resumes.  Usage: Rscript dev/syntheses/biotime_tream/07_models.R [dataset] [programme ...]
source("dev/syntheses/biotime_tream/00_common.R"); suppressMessages(pkgload::load_all(".", quiet = TRUE))
LAMBDA <- Sys.getenv("MODEL_LAMBDA", "0"); LAM <- if (LAMBDA == "gcv") "gcv" else as.numeric(LAMBDA)       # 0: unpenalised (first run); "gcv": ridge penalty chosen in sample by GCV
SET <- Sys.getenv("MODEL_SET", "four")                                    # "four": temperature, precipitation, agriculture, urban; "hlc": temperature, precipitation, human_land_cover = agriculture + urban
QS <- as.integer(strsplit(Sys.getenv("MODEL_ORDERS", "2,3,4"), ",")[[1]]); BUDGET <- as.integer(Sys.getenv("MODEL_BUDGET", "100")); CORES <- as.integer(Sys.getenv("MODEL_CORES", "3")); MD <- file.path(PREP, paste0(if (LAMBDA == "0") "models" else paste0("models_", LAMBDA), if (SET == "four") "" else paste0("_", SET))); dir.create(MD, showWarnings = FALSE)
FORM <- if (SET == "hlc") ~ temperature_max + precipitation + human_land_cover else ~ temperature_max + precipitation + agriculture_cover + urban_cover
PRED <- if (SET == "hlc") c("temperature_max", "precipitation", "human_land_cover") else c("temperature_max", "precipitation", "agriculture_cover", "urban_cover")
args <- commandArgs(TRUE); dsets <- if (length(args)) args[1] else c("tream", "biotime"); only <- if (length(args) > 1) args[-1] else NULL
all_lags <- function(t) { u <- sort(unique(t)); if (length(u) < 2) numeric() else sort(unique(round(as.vector(stats::dist(u)), 8))) }
fit_one <- function(tag, g, sy, cm) {
  s <- sy[programme == g]; c0 <- cm[programme == g]; out <- list()
  W <- dcast(c0, site + year ~ taxon, value.var = "abundance", fun.aggregate = sum, fill = 0); W <- as.data.frame(W)
  pred <- as.data.frame(s[, c("site", "year", PRED), with = FALSE]); sp <- unique(as.data.frame(s[, .(site, lon, lat)])); rownames(sp) <- sp$site; sp$site <- NULL
  rel_ok <- tag == "tream" || all(s$abundance_available %in% TRUE); lags <- all_lags(s$year); nsite_max <- max(s[, .N, by = year]$N)
  for (q in QS[QS <= nsite_max]) for (m in c("incidence", if (rel_ok) "relative")) {
    ck <- file.path(MD, sprintf("%s_%s_%s_q%d.rds", tag, gsub("[^A-Za-z0-9_]", "_", g), m, q)); if (file.exists(ck)) { out[[length(out) + 1L]] <- readRDS(ck); next }
    r <- tryCatch({
      tr <- st_transitions(W, pred, space = sp, space.type = "lonlat", time = "year", interval = lags, q = q, budget = BUDGET, metric = m, seed = 1L)
      dec <- st_decompose(tr)$metacommunity; mod <- suppressWarnings(st_change_model(FORM, tr, lambda = LAM)); ct <- st_contributions(mod)
      cmp <- ct$compensation[ct$compensation$level == "metacommunity", , drop = FALSE]
      list(status = "ok", decomposition = data.table(dec), deviance = data.table(mod$deviance), derived = data.table(mod$derived), contributions = data.table(ct$by_metacommunity), compensation = data.table(cmp), diagnostics = data.table(ct$diagnostics), model_diagnostics = data.table(mod$diagnostics), lambda = mod$lambda, contrasts = length(unique(tr$rows$period)))
    }, error = function(e) list(status = conditionMessage(e)))
    r$key <- data.table(dataset = tag, programme = g, metric = m, q = q, sites = uniqueN(s$site), years = uniqueN(s$year), lags = length(lags)); saveRDS(r, ck); out[[length(out) + 1L]] <- r }
  out }
for (tag in dsets) {
  sy <- fread(file.path(PREP, paste0(tag, "_site_years_final.csv"))); sy[, `:=`(site = as.character(site), programme = as.character(programme))]
  if (tag == "tream") sy[, abundance_available := TRUE]
  sy[, human_land_cover := agriculture_cover + urban_cover]                       # percentage of the 5 km circle under cropland or urban cover, per site-year
  cm <- fread(file.path(PREP, paste0(tag, "_community_final_long.csv.gz"))); cm[, `:=`(site = as.character(site), programme = as.character(programme))]; cm <- cm[abundance > 0 | tag == "biotime"]
  if (tag == "biotime") cm[abundance <= 0, abundance := 1]                          # presence records without abundance (biomass-only) enter incidence only; relative abundance is skipped for those studies
  gs <- sort(unique(sy$programme)); if (!is.null(only)) gs <- intersect(gs, only); cat(tag, ":", length(gs), "metacommunities\n"); t0 <- Sys.time()
  res <- parallel::mclapply(gs, function(g) tryCatch(fit_one(tag, g, sy, cm), error = function(e) list(list(status = conditionMessage(e), key = data.table(dataset = tag, programme = g)))), mc.cores = CORES, mc.preschedule = FALSE)
  cat(tag, "done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
}
