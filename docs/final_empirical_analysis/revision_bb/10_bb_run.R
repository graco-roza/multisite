# 10_bb_run.R: resumable runner. Usage (from final/): NCORES=8 B=200 Rscript revision_bb/10_bb_run.R [BM:2 ...]. Per-cell RDS in revision_bb/cells/.
source("revision_bb/00_bb_common.R"); NC <- as.integer(Sys.getenv("NCORES", "6")); B <- as.integer(Sys.getenv("B", "200"))
cells <- commandArgs(TRUE); if (!length(cells)) cells <- c(paste0("BM:", c(2, 3, 4, 5, 6, 8, 10, 12)), paste0("ZP:", c(2, 3, 4, 5)))
for (cc in cells) { tx <- sub(":.*", "", cc); k <- as.integer(sub(".*:", "", cc)); f <- sprintf("revision_bb/cells/%s_k%02d_B%d.rds", tx, k, B); if (file.exists(f)) { message("skip ", f); next }
  t0 <- Sys.time(); S <- bb_setup(tx, k); seeds <- 9000L * k + seq_len(B)
  res <- mclapply(c(0L, seq_len(B)), function(r) bb_rep(S, r, if (r == 0L) NA else seeds[r]), mc.cores = NC, mc.preschedule = FALSE)
  ok <- !vapply(res, function(z) !is.null(z$error), logical(1)); saveRDS(list(tx = tx, k = k, B = B, n_sites = S$n, results = res, ok = ok, grids = S$grids), f)
  message(cc, ": ", sum(ok), "/", length(res), " replicates ok; ", format(Sys.time() - t0)) }
