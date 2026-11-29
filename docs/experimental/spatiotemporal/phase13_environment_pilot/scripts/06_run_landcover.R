# Same joint model on the same site-years (2001 onwards), with climate only and with climate plus land cover (variables that vary across years, SD > 0.01).
source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R"); suppressMessages(library(data.table))
D <- Sys.getenv("ST12_DIR"); out <- "docs/experimental/spatiotemporal/phase13_environment_pilot/results/"
regs <- readRDS(file.path(D, "p13_regions.rds")); env <- fread(paste0(out, "environment_annual.csv")); lc <- fread(paste0(out, "landcover_annual.csv")); res_imp <- list(); res_sc <- list(); status <- list()
for (r in unique(lc$regional_level)) { x <- regs[[r]]; e <- merge(env[regional_level == r], lc[regional_level == r, .(year, woody, human)], by = "year"); if (nrow(e) < 8) next
  land <- c("woody", "human")[sapply(c("woody", "human"), function(v) sd(e[[v]]) > .01)]
  k <- match(x$records$time, e$year); ok <- !is.na(k); rec <- x$records[ok, ]; X <- x$X[ok, , drop = FALSE]; X <- X[, colSums(X) > 0, drop = FALSE]
  for (spec in c("climate", "climate_land")) { if (spec == "climate_land" && !length(land)) next
    vars <- c("temperature", "precipitation", if (spec == "climate_land") land); E <- as.matrix(e[k[ok], ..vars])
    p <- tryCatch(st5_input(rec, incidence = X, env = E), error = function(m) NULL); if (is.null(p)) next; xy <- x$coords[p$sites, , drop = FALSE]
    for (q in c(2L, 4L)) { j <- tryCatch(st8_joint(p, q, "incidence", method = "temporal", coords = xy, budget = 300L), error = function(m) { message(r, " ", spec, " q", q, ": ", conditionMessage(m)); NULL })
      if (!is.null(j) && nrow(j$importance)) { res_imp[[length(res_imp) + 1]] <- cbind(regional_level = r, spec = spec, q = q, n_land = length(land), j$importance); res_sc[[length(res_sc) + 1]] <- cbind(regional_level = r, spec = spec, q = q, j$scores) } } }
  status[[r]] <- data.table(regional_level = r, years = nrow(e), land_variables_used = paste(land, collapse = "+")); cat(r, "done\n") }
fwrite(rbindlist(res_imp, fill = TRUE), paste0(out, "landcover_joint_importance.csv")); fwrite(rbindlist(res_sc, fill = TRUE), paste0(out, "landcover_joint_scores.csv")); fwrite(rbindlist(status), paste0(out, "landcover_status.csv"))
