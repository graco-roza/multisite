# Observed dynamic components and ecological compensation for every study with matched support (subset A). No environment involved. q = 2 and 4; annual transitions and longer lags separately.
source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R"); source("docs/experimental/spatiotemporal/phase17_compensation/R/st17.R")
S <- Sys.getenv("P16_DIR"); R17 <- "docs/experimental/spatiotemporal/phase17_compensation/results/"; inp <- readRDS(file.path(S, "p17_inputs.rds")); budget <- as.integer(Sys.getenv("P17_BUDGET", "300")); tag <- Sys.getenv("P17_TAG", "b300")
one <- function(r) { x <- inp[[r]]; p <- st17_p(x, use_env = FALSE); span <- max(p$times) - min(p$times); res <- list(); ids <- list()
  for (q in c(2L, 4L)) { za <- st17_data(p, q, 1, budget); zl <- if (span >= 2) st17_data(p, q, seq(2, span), budget) else NULL
    for (nm in c("annual", "long")) { z <- if (nm == "annual") za else zl; if (is.null(z)) next; res[[paste(q, nm)]] <- st17_table(z, r, q); ids[[paste(q, nm)]] <- data.table(study = r, q = q, set = nm, eligible_combinations = z$eligible, sampled = nrow(z$a), identity_error = z$identity_error) } }
  list(tables = res, ids = ids) }
out <- parallel::mclapply(names(inp), function(r) tryCatch(one(r), error = function(e) list(error = conditionMessage(e), study = r)), mc.cores = as.integer(Sys.getenv("P17_WORKERS", "6")), mc.preschedule = FALSE)
err <- Filter(function(o) !is.null(o$error), out); if (length(err)) { cat("errors:", length(err), "\n"); print(sapply(err, `[[`, "error")) }
tb <- rbindlist(unlist(lapply(Filter(function(o) is.null(o$error), out), `[[`, "tables"), recursive = FALSE)); ids <- rbindlist(unlist(lapply(Filter(function(o) is.null(o$error), out), `[[`, "ids"), recursive = FALSE))
saveRDS(tb, file.path(S, paste0("p17_combos_", tag, ".rds"))); fwrite(ids, paste0(if (tag == "b300") R17 else file.path(S, ""), "support_", tag, ".csv")); cat("max identity error over all combinations:", max(ids$identity_error), "\n")
tb[, lagcat := st17_lagcat(lag)]; tb[, c("H", "F") := .(-(LH + GH), LD + GD)]; tb[, c("N", "A") := .(F - H, F + H)]; tb[, K := A - abs(N)]; tb[, C := ifelse(A > 1e-12, K / A, NA_real_)]
con <- tb[, .(n_combos = .N, initial = initial[1], final = final[1], lag = lag[1], LH = mean(LH, na.rm = TRUE), LD = mean(LD, na.rm = TRUE), GH = mean(GH, na.rm = TRUE), GD = mean(GD, na.rm = TRUE), dD = mean(D1 - D0, na.rm = TRUE), D0 = mean(D0, na.rm = TRUE), zero_sharing = mean(Z0 == 0, na.rm = TRUE),
  mean_K_comb = mean(K, na.rm = TRUE), mean_A_comb = mean(A, na.rm = TRUE), mean_C_comb = mean(C, na.rm = TRUE)), .(study, q, period, lagcat)]
con[, c("H", "F") := .(-(LH + GH), LD + GD)]; con[, c("N", "A") := .(F - H, F + H)]; con[, K_agg := A - abs(N)]; con[, C_agg := ifelse(A > 1e-12, K_agg / A, NA_real_)]; con[, B := ifelse(A > 1e-12, N / A, NA_real_)]
sfx <- if (tag == "b300") "" else paste0("_", tag); od <- if (tag == "b300") R17 else file.path(S, "")
fwrite(con[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 6) else z)], paste0(od, "dynamic_components", sfx, ".csv"))
stu <- con[, .(n_contrasts = .N, n_combos = sum(n_combos), LH = mean(LH), LD = mean(LD), GH = mean(GH), GD = mean(GD), H = mean(H), F = mean(F), D0 = mean(D0), zero_sharing = mean(zero_sharing), K_comb = mean(mean_K_comb), A_comb = mean(mean_A_comb), C_comb = mean(mean_C_comb, na.rm = TRUE), K_contrast = mean(K_agg), A_contrast = mean(A), mean_lag = mean(lag)), .(study, q, lagcat)]
stu[, c("N", "A") := .(F - H, F + H)]; stu[, K_study := A - abs(N)]; stu[, C_study := ifelse(A > 1e-12, K_study / A, NA_real_)]; stu[, B_study := ifelse(A > 1e-12, N / A, NA_real_)]
stu[, c("K_within_combinations", "K_among_combinations", "K_among_contrasts") := .(K_comb, K_contrast - K_comb, K_study - K_contrast)]
fwrite(stu[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 6) else z)], paste0(od, "ecological_compensation", sfx, ".csv")); cat("studies with matched support: q2", uniqueN(stu[q == 2, study]), " q4", uniqueN(stu[q == 4, study]), "\n")
print(stu[lagcat == "annual", .(studies = .N, median_H = median(H), median_F = median(F), median_A = median(A), median_absN = median(abs(N)), median_C_study = median(C_study, na.rm = TRUE), median_C_comb = median(C_comb, na.rm = TRUE)), q])
