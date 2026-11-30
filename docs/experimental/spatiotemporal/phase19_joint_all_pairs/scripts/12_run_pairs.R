# Phase XIX driver: one joint model per study (65 non-marine studies), all site-time pairs at q = 2.
for (f in c("phase8_dynamic_zeta/scripts/common.R", "phase17_compensation/R/st17.R", "phase19_joint_all_pairs/R/st20.R")) source(file.path("docs/experimental/spatiotemporal", f))
S <- Sys.getenv("P16_DIR"); dir.create(file.path(S, "p20_fits"), showWarnings = FALSE); inp <- readRDS(file.path(S, "p17_inputs.rds")); only <- Sys.getenv("P20_ONLY", ""); nm <- if (nzchar(only)) strsplit(only, ",")[[1]] else names(inp)
bud <- as.integer(Sys.getenv("P20_BUDGET", "30000"))
run1 <- function(r) { f <- file.path(S, "p20_fits", paste0(r, "_", bud, "_v2.rds")); if (file.exists(f)) return(readRDS(f)); o <- tryCatch(st20_run(r, inp, bud), error = function(e) list(study = r, fail = paste("error:", conditionMessage(e)))); saveRDS(o, f); o }
res <- parallel::mclapply(nm, run1, mc.cores = as.integer(Sys.getenv("P17_WORKERS", "8")), mc.preschedule = FALSE); bad <- Filter(function(o) !is.list(o) || !is.null(o$fail), res); ok <- Filter(function(o) is.list(o) && is.null(o$fail), res)
cat("studies run:", length(ok), " failed:", length(bad), "\n"); for (b in bad) cat(if (is.list(b)) b$study else "?", if (is.list(b)) b$fail else as.character(b), "\n")
R <- "docs/experimental/spatiotemporal/phase19_joint_all_pairs/results/"; sfx <- if (bud == 30000L) "" else paste0("_b", bud)
cb <- function(n) rbindlist(lapply(ok, `[[`, n), fill = TRUE); fwrite(cb("classes"), paste0(R, "class_explained", sfx, ".csv")); fwrite(cb("studytab"), paste0(R, "study_partition", sfx, ".csv")); fwrite(cb("imp"), paste0(R, "predictor_accounting", sfx, ".csv")); fwrite(cb("diag"), paste0(R, "model_diagnostics", sfx, ".csv")); fwrite(cb("nuis"), paste0(R, "nuisance_accounting", sfx, ".csv"))
if (length(bad)) fwrite(rbindlist(lapply(bad, function(b) data.table(study = if (is.list(b)) b$study else NA, fail = if (is.list(b)) b$fail else as.character(b)))), paste0(R, "failures", sfx, ".csv"))
