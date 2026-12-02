# Check of the fix before any synthesis-wide rerun: the three diagnostic fits (extreme contributions) and three unaffected fits are refitted unpenalised (lambda = 0, the previous model)
# and with the ridge penalty chosen by in-sample GCV (lambda = "gcv"). Extreme combinations are now left out of the contribution summaries in both.
# Expected: the extreme share and G_env / A of the affected fits fall to plausible values; the unaffected fits barely change (R2, G_env, compensation).
source("dev/syntheses/biotime_tream/00_common.R"); suppressMessages(pkgload::load_all(".", quiet = TRUE))
OUT <- file.path(RES, "overflow_diagnostics"); PRED <- c("temperature_max", "precipitation", "agriculture_cover", "urban_cover"); FORM <- ~ temperature_max + precipitation + agriculture_cover + urban_cover
EX <- data.table(dataset = c("biotime", "biotime", "tream", "tream", "biotime", "tream"), programme = c("421", "459", "Germany_3", "Sweden_2_1", "849", "Spain_1"), metric = c("incidence", "incidence", "relative", "relative", "relative", "incidence"), q = 2L,
                 role = c("affected", "affected", "affected", "unaffected", "unaffected", "unaffected"))
all_lags <- function(t) { u <- sort(unique(t)); sort(unique(round(as.vector(stats::dist(u)), 8))) }
setup <- function(tag, g) {
  sy <- fread(file.path(PREP, paste0(tag, "_site_years_final.csv")))[as.character(programme) == g]; sy[, site := as.character(site)]
  cm <- fread(file.path(PREP, paste0(tag, "_community_final_long.csv.gz")))[as.character(programme) == g]; cm[, site := as.character(site)]; if (tag == "biotime") cm[abundance <= 0, abundance := 1]
  W <- as.data.frame(dcast(cm, site + year ~ taxon, value.var = "abundance", fun.aggregate = sum, fill = 0)); pred <- as.data.frame(sy[, c("site", "year", PRED), with = FALSE])
  sp <- unique(as.data.frame(sy[, .(site, lon, lat)])); rownames(sp) <- sp$site; sp$site <- NULL; list(W = W, pred = pred, sp = sp, years = sy$year) }
res <- list(); coef_rows <- list()
for (i in seq_len(nrow(EX))) { e <- EX[i]; d <- setup(e$dataset, e$programme)
  tr <- st_transitions(d$W, d$pred, space = d$sp, space.type = "lonlat", time = "year", interval = all_lags(d$years), q = e$q, budget = 100L, metric = e$metric, seed = 1L)
  for (lam in list(0, "gcv")) { m <- suppressWarnings(st_change_model(FORM, tr, lambda = lam)); ct <- st_contributions(m); cmp <- ct$compensation[ct$compensation$level == "metacommunity", ]
    env <- m$coefficients[m$coefficients$model == "full" & grepl(":", m$coefficients$term) & m$coefficients$status == "estimated", ]
    res[[length(res) + 1L]] <- data.table(example = sprintf("%s %s %s q%d", e$dataset, e$programme, e$metric, e$q), role = e$role, lambda = if (identical(lam, 0)) "0 (unpenalised)" else "gcv",
      lambda_by_part = paste(signif(m$lambda, 2), collapse = " / "), max_abs_env_coefficient = max(abs(env$coefficient)), R2_A = m$derived$R2_full[m$derived$response == "A"], R2_N = m$derived$R2_full[m$derived$response == "N"],
      D2_full_mean = mean(m$deviance$D2_full), extreme_share = ct$diagnostics$extreme_share, G_env = cmp$G_env, observed_A = cmp$observed_A, G_env_over_A = cmp$G_env / cmp$observed_A, prop_within = cmp$prop_within, prop_between = cmp$prop_between, prop_total = cmp$prop_total) }
  cat(e$programme, "done\n") }
r <- rbindlist(res); fwrite(r, file.path(OUT, "ridge_check.csv")); print(r[, .(example, lambda, lambda_by_part, max_abs_env_coefficient = signif(max_abs_env_coefficient, 3), R2_A = round(R2_A, 3), extreme_share = round(extreme_share, 3), G_env_over_A = signif(G_env_over_A, 3), prop_total = round(prop_total, 3))])
