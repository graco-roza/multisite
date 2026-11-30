# Phase XVII diagnostic extension at spatial order k = 2: unpenalised fits, deviance explained, coefficients, response functions, contrasts and environmental compensation.
source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R"); source("docs/experimental/spatiotemporal/phase17_compensation/R/st17.R"); source("docs/experimental/spatiotemporal/phase17_compensation/R/st18.R")
S <- Sys.getenv("P16_DIR"); R17 <- "docs/experimental/spatiotemporal/phase17_compensation/results/"; inp <- readRDS(file.path(S, "p17_inputs.rds")); dir.create(file.path(S, "p18_fits"), showWarnings = FALSE)
aud <- fread(paste0(R17, "input_audit.csv")); meta <- aud[, .(study = regional_level, realm, taxon, source_database)]
run1 <- function(r) { f <- file.path(S, "p18_fits", paste0(r, ".rds")); if (file.exists(f)) return(readRDS(f)); o <- tryCatch(st18_study(r, inp), error = function(e) list(study = r, fail = paste("error:", conditionMessage(e)))); saveRDS(o, f); o }
res <- parallel::mclapply(names(inp), run1, mc.cores = as.integer(Sys.getenv("P17_WORKERS", "8")), mc.preschedule = FALSE)
ok <- Filter(function(o) is.null(o$fail), res); bad <- Filter(function(o) !is.null(o$fail), res); cat("fitted studies:", length(ok), " not fitted:", length(bad), "\n")
cb <- function(n) rbindlist(lapply(ok, `[[`, n), fill = TRUE); addm <- function(x) merge(x, meta, by = "study", all.x = TRUE)
lab <- function(term) { v <- ifelse(grepl(":", term), sub(":.*", "", term), NA_character_); s <- sub(".*:", "", term)
  f <- fifelse(term == "(Intercept)", "intercept", fifelse(s == "P", "initial_position", fifelse(grepl("^S[123]$", s), paste0("initial_spread_ispline", sub("S", "", s)), fifelse(s == "Q", "initial_position_quadratic", fifelse(s == "dP", "change_in_position", fifelse(grepl("^dS[123]$", s), paste0("change_in_spread_ispline", sub("dS", "", s)), fifelse(term %in% c("space", "latitude", "longitude"), "nuisance_geography", "nuisance")))))))
  list(variable = v, feature = f) }
cf <- cb("coefs"); l <- lab(cf$term); cf[, `:=`(variable = l$variable, feature = l$feature, record_type = "coefficient")]; cf[, k := 2L]
pr <- cb("params"); pr[, `:=`(record_type = "variable_parameter", k = 2L)]
out <- rbind(addm(cf)[, .(study, realm, taxon, source_database, k, record_type, component, model, term, variable, feature, coefficient, column_center, column_scale, status)], addm(pr)[, .(study, realm, taxon, source_database, k, record_type, variable, parameter, value, unit)], fill = TRUE)
fwrite(out[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 8) else z)], paste0(R17, "model_coefficients_k2.csv"))
cu <- addm(cb("curves")); cu[, k := 2L]; fwrite(cu[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 6) else z)], paste0(R17, "response_curves_k2.csv"))
ct <- addm(cb("contrasts")); ct[, k := 2L]; fwrite(ct[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 6) else z)], paste0(R17, "response_contrasts_k2.csv"))
# environmental compensation per study x variable x feature
sA <- rbindlist(lapply(ok, function(o) data.table(study = o$study, A_observed = o$mean_gross))); ec <- merge(ct, sA, by = "study")
ec[, K_env := abs(dH) + abs(dF) - abs(dN)]; ec[, C_env := ifelse(abs(dH) + abs(dF) > 0, K_env / (abs(dH) + abs(dF)), NA_real_)]
ec[, pattern := fifelse(dH > 0 & dF > 0, "H up, F up", fifelse(dH < 0 & dF < 0, "H down, F down", fifelse(dH > 0 & dF < 0, "favours homogenisation (H up, F down)", fifelse(dH < 0 & dF > 0, "favours differentiation (H down, F up)", NA_character_))))]
ec[, negligible := (abs(dH) + abs(dF)) < 0.05 * A_observed]
fwrite(ec[, .(study, realm, taxon, source_database, k, variable, feature, contrast_size, unit, dH, dF, dN, dA, K_env, C_env, pattern, negligible, A_observed, n_rows, share_supported, extreme_flag)][, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 6) else z)], paste0(R17, "environmental_compensation_k2.csv"))
# deviance explained
dv <- addm(cb("dev")); dr <- addm(cb("derived")); dv[, `:=`(k = 2L, response_type = "component (Poisson deviance)")]; dr[, `:=`(k = 2L, response_type = "derived (R2)")]
fwrite(rbind(dv[, .(study, realm, taxon, source_database, k, response_type, response = component, D2_full, D2_nuisance, D2_env, dD2_env, dev_null, dev_nuisance, dev_full, nested_ok)], dr[, .(study, realm, taxon, source_database, k, response_type, response, R2_full, R2_nuisance, dR2_env)], fill = TRUE)[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 6) else z)], paste0(R17, "deviance_explained_k2.csv"))
# diagnostics
dg <- addm(cb("diag")); dg[, k := 2L]; st <- rbindlist(lapply(ok, function(o) data.table(study = o$study, n_matched_combinations_valid = o$n_rows, n_contrasts = o$n_contrasts, feature_reconstruction_max_error = o$reconstruction_error)))
fl <- rbindlist(lapply(bad, function(o) data.table(study = o$study, status = paste("not fitted:", o$fail)))); dgs <- merge(dg, st, by = "study", all.x = TRUE)
fwrite(rbind(dgs, merge(fl, meta, by = "study", all.x = TRUE)[, k := 2L], fill = TRUE)[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 6) else z)], paste0(R17, "model_diagnostics_k2.csv"))
cat("diagnostics: components x models fitted", nrow(dg), " non-converged:", dg[model != "null" & converged == FALSE, .N], " saturated:", dg[model == "full" & saturated == TRUE, .N], " nonfinite:", dg[nonfinite_predictions > 0, .N], " nested violated:", dv[nested_ok == FALSE, .N], "\n")
cat("max feature reconstruction error:", max(st$feature_reconstruction_max_error), "\n"); if (nrow(fl)) print(fl)
# cross-study descriptive synthesis
summ <- function(d, label) d[, {
  m <- function(x) median(x, na.rm = TRUE); sh <- function(x) mean(x, na.rm = TRUE); ne <- !extreme_flag
  .(realm = label, studies = uniqueN(study), contrast_size_median = m(contrast_size), median_dLH = m(dLH), median_dLD = m(dLD), median_dGH = m(dGH), median_dGD = m(dGD), median_dH = m(dH), median_dF = m(dF), median_dN = m(dN), median_dA = m(dA),
    median_dH_excl_extreme = m(dH[ne]), median_dF_excl_extreme = m(dF[ne]), median_dN_excl_extreme = m(dN[ne]), median_dA_excl_extreme = m(dA[ne]), median_K_env_excl_extreme = m(K_env[ne]), median_C_env_excl_extreme = m(C_env[ne]), share_extreme = mean(extreme_flag), n_undefined = sum(!is.finite(dH) | !is.finite(dF)),
    median_K_env = m(K_env), median_C_env = m(C_env), median_C_env_nonnegligible = m(C_env[negligible == FALSE]), share_negligible = sh(negligible),
    share_dH_pos = sh(dH > 0), share_dH_neg = sh(dH < 0), share_dF_pos = sh(dF > 0), share_dF_neg = sh(dF < 0), share_dN_pos = sh(dN > 0), share_dN_neg = sh(dN < 0), share_dA_pos = sh(dA > 0), share_dA_neg = sh(dA < 0),
    n_H_up_F_up = sum(pattern == "H up, F up", na.rm = TRUE), n_H_down_F_down = sum(pattern == "H down, F down", na.rm = TRUE), n_favours_homogenisation = sum(grepl("favours homogenisation", pattern)), n_favours_differentiation = sum(grepl("favours differentiation", pattern)),
    share_H_up_F_up = sh(pattern == "H up, F up"), share_H_down_F_down = sh(pattern == "H down, F down"), share_favours_homogenisation = sh(grepl("favours homogenisation", pattern)), share_favours_differentiation = sh(grepl("favours differentiation", pattern)))
}, .(variable, feature)]
sm <- rbind(summ(ec, "all"), summ(ec[realm == "Terrestrial"], "Terrestrial"), summ(ec[realm == "Freshwater"], "Freshwater")); sm[, k := 2L]
fwrite(sm[, lapply(.SD, function(z) if (is.numeric(z) && !is.integer(z)) signif(z, 5) else z)], paste0(R17, "response_summary_k2.csv")); cat("tables written\n")
