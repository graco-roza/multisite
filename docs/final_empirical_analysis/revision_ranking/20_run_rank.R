# 20_run_rank.R: calibrate truths, compute reference importance for every scenario cell, then 50 replicates per cell (resumable; one RDS per unit).
# Usage (from final/): ZG_LIB6=<lib> NCORES=7 Rscript revision_ranking/20_run_rank.R
source("revision_ranking/10_rank_rep.R"); NC <- as.integer(Sys.getenv("NCORES", "7")); NREP <- as.integer(Sys.getenv("NREP", "50")); dir.create("revision_ranking/logs/units", showWarnings = FALSE)
cat("== calibrating truths\n")
cj <- c(lapply(c(2L, 3L, 5L, 10L), function(k) list("known", "contrast", k)), lapply(c(2L, 5L), function(k) list("known", "equal", k)), lapply(c(2L, 5L), function(k) list("meta", "equal", k)))
invisible(mclapply(cj, function(j) if (j[[1]] == "known") calibrate_known(j[[3]], j[[2]]) else calibrate_meta(j[[3]], j[[2]]), mc.cores = min(NC, length(cj)), mc.preschedule = FALSE))
cat("== reference importance\n"); invisible(mclapply(seq_len(nrow(SCEN)), function(i) make_ref(SCEN[i, ]), mc.cores = min(NC, nrow(SCEN)), mc.preschedule = FALSE))
cat("== replicates\n"); U <- expand.grid(i = seq_len(nrow(SCEN)), rep = seq_len(NREP)); U <- U[order(U$rep, U$i), ]; if (Sys.getenv("REV") == "1") U <- U[rev(seq_len(nrow(U))), ]   # REV=1: second worker pool processing the units in reverse order (completed units are skipped)
one <- function(j) { sc <- SCEN[U$i[j], ]; f <- sprintf("revision_ranking/logs/units/%s_%03d.rds", sc$id, U$rep[j]); if (file.exists(f)) return(TRUE)
  r <- tryCatch(run_rep(sc, U$rep[j]), error = function(e) { message("ERR ", sc$id, " rep ", U$rep[j], ": ", conditionMessage(e)); NULL }); if (!is.null(r)) saveRDS(r, f); !is.null(r) }
t0 <- Sys.time(); ok <- unlist(mclapply(seq_len(nrow(U)), one, mc.cores = NC, mc.preschedule = FALSE)); cat("done", sum(ok), "of", nrow(U), "in", format(Sys.time() - t0), "\n")
