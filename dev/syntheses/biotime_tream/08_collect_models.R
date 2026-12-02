# Collect the checkpointed fits of 07_models.R into tables, and describe across metacommunities (no tests, no meta-analysis):
# how often drivers push net change in opposite directions, how much of their gross contribution cancels, and how this changes along zeta order (occupancy) and between incidence and relative abundance (numerical dominance).
source("dev/syntheses/biotime_tream/00_common.R"); LAMBDA <- Sys.getenv("MODEL_LAMBDA", "0"); SFX <- if (LAMBDA == "0") "" else paste0("_", LAMBDA); MD <- file.path(PREP, paste0("models", SFX)); OUT <- file.path(RES, paste0("models", SFX)); dir.create(OUT, showWarnings = FALSE)
fs <- list.files(MD, pattern = "\\.rds$", full.names = TRUE); rs <- lapply(fs, readRDS)
grab <- function(k) rbindlist(lapply(rs, function(r) if (!is.null(r[[k]])) cbind(r$key, r[[k]])), fill = TRUE)
status <- rbindlist(lapply(rs, function(r) cbind(r$key, status = r$status)), fill = TRUE); fwrite(status, file.path(OUT, "model_status.csv"))
dec <- grab("decomposition"); dev <- grab("deviance"); der <- grab("derived"); con <- grab("contributions"); cmp <- grab("compensation")
fwrite(dec, file.path(OUT, "decomposition_by_fit.csv")); fwrite(dev, file.path(OUT, "deviance_by_fit.csv")); fwrite(der, file.path(OUT, "derived_R2_by_fit.csv")); fwrite(con, file.path(OUT, "driver_contributions_by_fit.csv")); fwrite(cmp, file.path(OUT, "compensation_by_fit.csv"))
cat("fits:", nrow(status), "| ok:", sum(status$status == "ok"), "\n"); print(status[status != "ok", .N, by = status][order(-N)][1:min(.N, 10)])
# per fit: do the four drivers push net change in opposite directions?
if (nrow(con)) {
  op <- con[, .(drivers_with_change = sum(abs(E_N) > 0), positive = sum(E_N > 0), negative = sum(E_N < 0), opposing = any(E_N > 0) & any(E_N < 0)), by = .(dataset, programme, metric, q)]
  fwrite(op, file.path(OUT, "opposing_drivers_by_fit.csv")) }
key <- c("dataset", "programme", "metric", "q")
tab <- Reduce(function(a, b) merge(a, b, by = key, all = TRUE), list(dec[, c(key, "H", "F", "N", "A", "C"), with = FALSE], cmp[, c(key, intersect(c("K_within_predictors", "K_between_predictors", "K_total", "G_env", "net_env", "prop_within", "prop_between", "prop_total", "negligible"), names(cmp))), with = FALSE], if (nrow(con)) op[, c(key, "opposing"), with = FALSE]))
fwrite(tab, file.path(OUT, "summary_by_fit.csv"))
sm <- tab[, .(fits = .N, median_observed_compensation_C = median(C, na.rm = TRUE), median_net_N = median(N, na.rm = TRUE), share_net_homogenising = mean(N < 0, na.rm = TRUE), share_drivers_opposing = mean(opposing, na.rm = TRUE),
  median_prop_within = median(prop_within, na.rm = TRUE), median_prop_between = median(prop_between, na.rm = TRUE), median_prop_total = median(prop_total, na.rm = TRUE), median_G_env_over_A = median(G_env / A, na.rm = TRUE), share_negligible = mean(negligible, na.rm = TRUE)), by = .(dataset, metric, q)]
setorder(sm, dataset, metric, q); fwrite(sm, file.path(OUT, "summary_across_metacommunities.csv")); print(sm, digits = 3)
