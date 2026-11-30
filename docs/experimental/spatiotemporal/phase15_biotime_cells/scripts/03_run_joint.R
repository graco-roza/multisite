# Phase VIII joint model per BioTIME study at cell level: climate only, or climate + land cover (P15_SPEC). Held-out year blocks, q = 2 and 4.
source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R"); suppressMessages(library(data.table))
D <- Sys.getenv("P15_DIR"); out <- "docs/experimental/spatiotemporal/phase15_biotime_cells/results/"; spec <- Sys.getenv("P15_SPEC", "climate_land"); sfx <- Sys.getenv("P15_SUFFIX", ""); only <- Sys.getenv("P15_ONLY", "")
regs <- readRDS(file.path(D, paste0("p15_regions", sfx, ".rds"))); env <- fread(paste0(out, "climate_cell_year.csv")); setkey(env, regional_level, site, year)
lc <- if (spec == "climate_land") fread(paste0(out, "landcover_cell_year.csv")) else NULL
res_imp <- list(); res_sc <- list(); status <- list(); if (nzchar(only)) regs <- regs[strsplit(only, ",")[[1]]]
for (r in names(regs)) { x <- regs[[r]]; rec <- x$records; e <- env[regional_level == r]; idx <- match(paste(rec$site, rec$time), paste(e$site, e$year)); ok <- !is.na(idx)
  vars <- c("temperature", "precipitation"); Ev <- as.matrix(e[idx[ok], ..vars])
  if (spec == "climate_land") { l <- lc[regional_level == r]; j <- match(paste(rec$site[ok], rec$time[ok]), paste(l$site, l$year)); Lm <- as.matrix(l[j, .(woody, human)]); ok2 <- complete.cases(Lm); keep <- which(ok)[ok2]; Ev <- cbind(Ev[ok2, , drop = FALSE], Lm[ok2, , drop = FALSE]); ok <- seq_len(nrow(rec)) %in% keep
    sdv <- apply(Ev, 2, sd); Ev <- Ev[, sdv > .01, drop = FALSE] }
  if (sum(ok) < 60 || ncol(Ev) < 1) { status[[r]] <- data.table(regional_level = r, spec = spec, status = "too few site-years with environment"); next }
  rr <- rec[ok, ]; X <- x$X[ok, , drop = FALSE]; X <- X[, colSums(X) > 0, drop = FALSE]
  p <- tryCatch(st5_input(rr, incidence = X, env = Ev), error = function(m) { message(r, ": ", conditionMessage(m)); NULL }); if (is.null(p)) { status[[r]] <- data.table(regional_level = r, spec = spec, status = "input failed"); next }
  xy <- x$coords[p$sites, , drop = FALSE]
  for (q in c(2L, 4L)) { t0 <- Sys.time(); j <- tryCatch(st8_joint(p, q, "incidence", method = "temporal", coords = xy, budget = as.integer(Sys.getenv("P15_BUDGET", "300"))), error = function(m) { message(r, " q", q, ": ", conditionMessage(m)); NULL })
    if (!is.null(j) && nrow(j$importance)) { res_imp[[length(res_imp) + 1]] <- cbind(regional_level = r, spec = spec, q = q, j$importance); res_sc[[length(res_sc) + 1]] <- cbind(regional_level = r, spec = spec, q = q, j$scores); status[[paste(r, q)]] <- data.table(regional_level = r, spec = spec, status = paste("ok q", q), site_years = nrow(rr), seconds = as.numeric(difftime(Sys.time(), t0, units = "secs"))) } else status[[paste(r, q)]] <- data.table(regional_level = r, spec = spec, status = paste("failed q", q)) }
  cat(r, "done\n") }
tag <- paste0(spec, sfx); fwrite(rbindlist(res_imp, fill = TRUE), paste0(out, "joint_importance_", tag, ".csv")); fwrite(rbindlist(res_sc, fill = TRUE), paste0(out, "joint_scores_", tag, ".csv")); fwrite(rbindlist(status, fill = TRUE), paste0(out, "joint_status_", tag, ".csv"))
