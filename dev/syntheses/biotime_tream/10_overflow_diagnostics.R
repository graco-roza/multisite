# Where does the "overflow" in the change models come from? Three affected fits are refitted one by one (nothing else is refitted, the model is unchanged) and traced step by step:
#   (1) fitted coefficients (st_change_model: unpenalised log-link quasi-Poisson per part, damped Newton),
#   (2) spline features and the counterfactual (is "no environmental change" inside the data?),
#   (3) inverse link (exp of the linear predictor), and
#   (4) the contribution calculation in st_contributions (E0 = no change, E1 = observed; e = d * mu0 * expm1(d) / d).
# Output: results/overflow_diagnostics/.
source("dev/syntheses/biotime_tream/00_common.R"); suppressMessages(pkgload::load_all(".", quiet = TRUE))
OUT <- file.path(RES, "overflow_diagnostics"); dir.create(OUT, showWarnings = FALSE)
PRED <- c("temperature_max", "precipitation", "agriculture_cover", "urban_cover"); FORM <- ~ temperature_max + precipitation + agriculture_cover + urban_cover
EX <- data.table(dataset = c("biotime", "biotime", "tream"), programme = c("421", "459", "Germany_3"), metric = c("incidence", "incidence", "relative"), q = 2L)
all_lags <- function(t) { u <- sort(unique(t)); sort(unique(round(as.vector(stats::dist(u)), 8))) }
setup <- function(tag, g) {                                                          # identical inputs to 07_models.R
  sy <- fread(file.path(PREP, paste0(tag, "_site_years_final.csv")))[as.character(programme) == g]; sy[, site := as.character(site)]
  cm <- fread(file.path(PREP, paste0(tag, "_community_final_long.csv.gz")))[as.character(programme) == g]; cm[, site := as.character(site)]; if (tag == "biotime") cm[abundance <= 0, abundance := 1]
  W <- as.data.frame(dcast(cm, site + year ~ taxon, value.var = "abundance", fun.aggregate = sum, fill = 0)); pred <- as.data.frame(sy[, c("site", "year", PRED), with = FALSE])
  sp <- unique(as.data.frame(sy[, .(site, lon, lat)])); rownames(sp) <- sp$site; sp$site <- NULL; list(W = W, pred = pred, sp = sp, years = sy$year) }
summ <- list(); per_part <- list(); col_rows <- list()
for (i in seq_len(nrow(EX))) {
  e <- EX[i]; id <- sprintf("%s_%s_%s_q%d", e$dataset, e$programme, e$metric, e$q); d <- setup(e$dataset, e$programme)
  tr <- st_transitions(d$W, d$pred, space = d$sp, space.type = "lonlat", time = "year", interval = all_lags(d$years), q = e$q, budget = 100L, metric = e$metric, seed = 1L)
  m <- suppressWarnings(st_change_model(FORM, tr)); X <- m$X; Y <- m$Y; vars <- m$basis$vars; n <- nrow(X)
  # --- (1) coefficients, on the standardised and on the original feature scale
  co <- rbindlist(lapply(names(m$B), function(j) { B <- m$B[[j]]; if (is.null(B)) return(NULL); cols <- names(B$center)
    data.table(part = j, feature = c("intercept", cols), b_standardised = B$b, scale = c(NA, B$scale), b_original_scale = c(B$b[1], B$b[-1] / B$scale)) }))
  grp <- m$columns[, c("name", "group", "predictor")]; co <- merge(co, data.table(feature = grp$name, group = grp$group, predictor = grp$predictor), by = "feature", all.x = TRUE); co[feature == "intercept", group := "intercept"]
  co[, kind := fifelse(grepl(":d(P|S[123])$", feature), "change", fifelse(grepl(":(P|Q|S[123])$", feature), "initial environment", group))]
  fwrite(co[order(part, -abs(b_standardised))], file.path(OUT, paste0("coefficients_", id, ".csv")))
  # --- (2) feature ranges; is zero change inside the observed range of every change feature?
  fr <- data.table(feature = colnames(X), min = apply(X, 2, min), max = apply(X, 2, max), sd = apply(X, 2, sd), distinct_values = apply(X, 2, function(u) length(unique(round(u, 10)))))
  fr[, change_feature := grepl(":d(P|S[123])$", feature)]; fr[change_feature == TRUE, zero_inside := min <= 0 & max >= 0]; fwrite(fr, file.path(OUT, paste0("feature_ranges_", id, ".csv")))
  # --- (3) and (4): linear predictors and fitted means with the observed change (E1) and with no change (E0), exactly as st_contributions computes them
  chg <- grep(":d(P|S[123])$", colnames(X), value = TRUE); Ymax <- apply(Y, 2, max)
  for (j in names(m$B)) { B <- m$B[[j]]; if (is.null(B)) next; cols <- names(B$center); cs <- setNames(B$b[-1] / B$scale, cols)
    Z <- sweep(sweep(X[, cols, drop = FALSE], 2, B$center), 2, B$scale, "/"); eta1 <- B$b[1] + drop(Z %*% B$b[-1]); dt <- drop(X[, intersect(cols, chg), drop = FALSE] %*% cs[intersect(cols, chg)]); eta0 <- eta1 - dt
    mu1 <- exp(eta1); mu0 <- exp(eta0); y <- Y[, match(j, c("LH", "LD", "GH", "GD"))]; fac <- ifelse(abs(dt) < 1e-8, 1 + dt / 2, expm1(dt) / dt); contrib <- dt * mu0 * fac
    dg <- m$diagnostics[m$diagnostics$model == "full" & m$diagnostics$component == j, ]
    per_part[[length(per_part) + 1L]] <- data.table(example = id, part = j, combinations = n, features = length(cols), rank = if (!is.null(dg$rank)) dg$rank else NA, converged = dg$converged, saturated = dg$saturated, low_df = dg$low_df,
      share_y_zero = mean(y == 0), y_max = Ymax[[j]], max_abs_b_standardised = max(abs(B$b[-1])), max_abs_b_change = max(abs(B$b[-1][cols %in% chg]), 0),
      eta1_min = min(eta1), eta1_max = max(eta1), mu1_max = max(mu1), mu1_over_2ymax = sum(!is.finite(mu1) | mu1 > 2 * Ymax[[j]]),
      dt_min = min(dt), dt_max = max(dt), eta0_min = min(eta0), eta0_max = max(eta0), eta0_above_709 = sum(eta0 > 709.78), mu0_max = max(mu0), mu0_over_2ymax = sum(!is.finite(mu0) | mu0 > 2 * Ymax[[j]]),
      contribution_nonfinite = sum(!is.finite(contrib)), contribution_max_abs = max(abs(contrib[is.finite(contrib)]), 0)) }
  # --- why are the coefficients large? collinearity of the standardised design and the partner of each large coefficient
  B <- m$B[["LD"]]; cols <- names(B$center); Zs <- sweep(sweep(X[, cols, drop = FALSE], 2, B$center), 2, B$scale, "/"); R <- suppressWarnings(cor(Zs)); diag(R) <- 0
  top <- co[part == "LD" & feature != "intercept"][order(-abs(b_standardised))][1:min(6, .N)]
  col_rows[[length(col_rows) + 1L]] <- data.table(example = id, feature = top$feature, b_standardised = top$b_standardised, partner = vapply(top$feature, function(f) colnames(R)[which.max(abs(R[f, ]))], ""),
    correlation_with_partner = vapply(top$feature, function(f) R[f, which.max(abs(R[f, ]))], 0), b_partner = vapply(top$feature, function(f) { pf <- colnames(R)[which.max(abs(R[f, ]))]; B$b[-1][match(pf, cols)] }, 0),
    condition_number = kappa(cbind(1, Zs), exact = TRUE))
  ct <- st_contributions(m); cmp <- ct$compensation[ct$compensation$level == "metacommunity", ]
  summ[[i]] <- data.table(example = id, sites = length(unique(tr$p$records$site)), years = length(unique(d$years)), combinations = n, extreme_share = ct$diagnostics$extreme_share, G_env = cmp$G_env, observed_A = cmp$observed_A,
    change_features = sum(fr$change_feature), change_features_zero_outside = sum(fr$change_feature & !fr$zero_inside, na.rm = TRUE), change_features_one_value = sum(fr$change_feature & fr$distinct_values <= 1))
  cat(id, "done\n") }
pp <- rbindlist(per_part); sm <- rbindlist(summ); fwrite(pp, file.path(OUT, "fitted_values_by_part.csv")); fwrite(sm, file.path(OUT, "examples_summary.csv")); cl <- rbindlist(col_rows); fwrite(cl, file.path(OUT, "collinearity_of_largest_coefficients_LD.csv")); print(cl, digits = 3)
print(sm); print(pp[, .(example, part, combinations, features, converged, saturated, low_df, share_y_zero, max_abs_b_standardised, eta1_max, mu1_over_2ymax, dt_min, eta0_max, eta0_above_709, mu0_over_2ymax, contribution_nonfinite)], digits = 3)
