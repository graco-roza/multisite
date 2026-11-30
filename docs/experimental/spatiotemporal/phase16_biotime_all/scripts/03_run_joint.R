# Phase VIII joint model per BioTIME study (as it comes). A class that cannot be estimated is reported as not estimable.
source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R"); suppressMessages(library(data.table))
S <- Sys.getenv("P16_DIR"); out <- "docs/experimental/spatiotemporal/phase16_biotime_all/results/"; sfx <- Sys.getenv("P16_SUFFIX", ""); bud <- as.integer(Sys.getenv("P16_BUDGET", "300")); only <- Sys.getenv("P16_ONLY", "")
regs <- readRDS(file.path(S, paste0("p16_regions", sfx, ".rds"))); env <- fread(paste0(out, "environment_cell_year", sfx, ".csv")); setkey(env, regional_level, site, year); if (nzchar(only)) regs <- regs[strsplit(only, ",")[[1]]]
res_imp <- list(); res_sc <- list(); status <- list()
for (r in names(regs)) { x <- regs[[r]]; rec <- x$records; e <- env[regional_level == r]; idx <- match(paste(rec$site, rec$time), paste(e$site, e$year)); ok <- !is.na(idx)
  Ev <- as.matrix(e[idx[ok], .(temperature, precipitation, woody, human)]); Ev <- Ev[, colMeans(is.na(Ev)) <= .5, drop = FALSE]; good <- complete.cases(Ev); ok[ok] <- good; Ev <- Ev[good, , drop = FALSE]; sdv <- apply(Ev, 2, function(z) if (length(z) > 1) sd(z) else 0); Ev <- Ev[, sdv > .01, drop = FALSE]
  base <- data.table(regional_level = r, site_years_in = nrow(rec), site_years_with_env = sum(ok), vars = paste(colnames(Ev), collapse = "+"))
  if (sum(ok) < 30 || ncol(Ev) < 1) { status[[r]] <- cbind(base, q = NA, status = "too few site-years with environment or no variable varies", seconds = NA); next }
  rr <- rec[ok, ]; X <- x$X[ok, , drop = FALSE]; X <- X[, colSums(X) > 0, drop = FALSE]
  p <- tryCatch(st5_input(rr, incidence = X, env = Ev), error = function(m) conditionMessage(m)); if (is.character(p)) { status[[r]] <- cbind(base, q = NA, status = paste("input failed:", p), seconds = NA); next }
  xy <- x$coords[p$sites, , drop = FALSE]
  for (q in c(2L, 4L)) { t0 <- Sys.time(); j <- tryCatch(st8_joint(p, q, "incidence", method = "temporal", coords = xy, budget = bud), error = function(m) conditionMessage(m)); dt <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    if (is.list(j) && !is.null(j$importance) && nrow(j$importance)) { res_imp[[length(res_imp) + 1]] <- cbind(regional_level = r, q = q, j$importance); res_sc[[length(res_sc) + 1]] <- cbind(regional_level = r, q = q, j$scores); status[[paste(r, q)]] <- cbind(base, q = q, status = "ok", seconds = dt) }
    else status[[paste(r, q)]] <- cbind(base, q = q, status = paste("failed:", if (is.character(j)) j else "no output"), seconds = dt) }
  cat(r, "done\n") }
tag <- paste0("b", bud, sfx); fwrite(rbindlist(res_imp, fill = TRUE), paste0(out, "joint_importance_", tag, ".csv")); fwrite(rbindlist(res_sc, fill = TRUE), paste0(out, "joint_scores_", tag, ".csv")); fwrite(rbindlist(status, fill = TRUE), paste0(out, "joint_status_", tag, ".csv"))
