# Phase VIII joint driver (spatial, temporal, mixed combinations) per pilot region, held-out year blocks, orders 2 and 4.
source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R"); suppressMessages(library(data.table))
D <- Sys.getenv("ST12_DIR"); out <- "docs/experimental/spatiotemporal/phase13_environment_pilot/results/"
regs <- readRDS(file.path(D, "p13_regions.rds")); env <- fread(paste0(out, "environment_annual.csv")); res_imp <- list(); res_sc <- list(); status <- list()
for (r in names(regs)) { x <- regs[[r]]; e <- env[regional_level == r]; if (!nrow(e)) { status[[r]] <- data.table(regional_level = r, status = "no environment"); next }
  vars <- if (all(is.na(e$precipitation))) "temperature" else c("temperature", "precipitation"); k <- match(x$records$time, e$year); ok <- !is.na(k); if (sum(ok) < 40) { status[[r]] <- data.table(regional_level = r, status = "too few site-years"); next }
  rec <- x$records[ok, ]; X <- x$X[ok, , drop = FALSE]; X <- X[, colSums(X) > 0, drop = FALSE]; E <- as.matrix(e[k[ok], ..vars])
  p <- tryCatch(st5_input(rec, incidence = X, env = E), error = function(m) { message(r, ": ", conditionMessage(m)); NULL }); if (is.null(p)) { status[[r]] <- data.table(regional_level = r, status = "input failed"); next }
  xy <- x$coords[p$sites, , drop = FALSE]
  for (q in c(2L, 4L)) { j <- tryCatch(st8_joint(p, q, "incidence", method = "temporal", coords = xy, budget = 300L), error = function(m) { message(r, " q", q, ": ", conditionMessage(m)); NULL })
    if (!is.null(j) && nrow(j$importance)) { res_imp[[length(res_imp) + 1]] <- cbind(regional_level = r, q = q, j$importance); res_sc[[length(res_sc) + 1]] <- cbind(regional_level = r, q = q, j$scores); status[[paste(r, q)]] <- data.table(regional_level = r, status = paste("ok q", q)) } else status[[paste(r, q)]] <- data.table(regional_level = r, status = paste("failed q", q)) }
  cat(r, "done\n") }
fwrite(rbindlist(res_imp, fill = TRUE), paste0(out, "joint_importance.csv")); fwrite(rbindlist(res_sc, fill = TRUE), paste0(out, "joint_scores.csv")); fwrite(rbindlist(status, fill = TRUE), paste0(out, "joint_status.csv"))
