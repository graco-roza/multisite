# Environmental models of matched dynamics (frozen Phase VIII), per study, wrapped to keep predictor-coalition predictions.
# Env vars: P17_Q, P17_BUDGET, P17_TAG, P17_GEO (1/0), P17_EFFORT (0/1), P17_METHOD (temporal|spatial), P17_LAGS (1|all), P17_ONLY, P17_WORKERS.
source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R"); source("docs/experimental/spatiotemporal/phase17_compensation/R/st17.R")
S <- Sys.getenv("P16_DIR"); R17 <- "docs/experimental/spatiotemporal/phase17_compensation/results/"; inp <- readRDS(file.path(S, "p17_inputs.rds"))
q <- as.integer(Sys.getenv("P17_Q", "2")); budget <- as.integer(Sys.getenv("P17_BUDGET", "300")); tag <- Sys.getenv("P17_TAG", paste0("q", q, "_b", budget)); geo <- Sys.getenv("P17_GEO", "1") == "1"; eff <- Sys.getenv("P17_EFFORT", "0") == "1"; method <- Sys.getenv("P17_METHOD", "temporal"); lags <- Sys.getenv("P17_LAGS", "1"); only <- Sys.getenv("P17_ONLY", "")
studies <- if (nzchar(only)) strsplit(only, ",")[[1]] else names(inp); studies <- studies[order(-sapply(studies, function(r) nrow(inp[[r]]$X)))]
blocks3 <- function(site, x, y, n = 3L) { z <- order(x, y); v <- integer(length(z)); v[z] <- cut(seq_along(z), n, labels = FALSE); setNames(v, site) }
one <- function(r) { x <- inp[[r]]; p <- st17_p(x, TRUE); base <- list(study = r, q = q)
  if (is.null(p) || !length(colnames(p$env))) return(list(base = base, fail = "no complete environment or no usable variable"))
  span <- max(p$times) - min(p$times); lag <- if (lags == "all") seq(1, span) else 1; z <- st17_data(p, q, lag, budget); if (is.null(z)) return(list(base = base, fail = "no matched contrasts with at least q cells at both endpoints"))
  nc <- length(unique(z$rows$period)); info <- list(study = r, q = q, n_obs = nrow(p$x), n_years = length(p$times), n_cells = length(p$sites), n_combos = nrow(z$a), n_contrasts = nc, eligible = z$eligible, vars = paste(colnames(p$env), collapse = "+"), B = nrow(z$a) >= 40 && nc >= 2)
  coords <- x$coords[p$sites, , drop = FALSE]; sb <- if (method == "spatial") blocks3(p$sites, coords[, 1], coords[, 2]) else NULL
  fits <- tryCatch(st17_fit(p, z, coords, method, sb, geography = geo, effort = eff), error = function(e) conditionMessage(e)); if (is.character(fits)) return(list(base = base, info = info, fail = paste("model error:", fits)))
  if (is.null(fits) || !length(fits)) return(list(base = base, info = info, fail = "no valid blocked fold (insufficient training or test support)"))
  info$C <- TRUE; info$folds <- length(fits); vars <- colnames(p$env); res <- list(); keep <- NULL
  for (pr in c("ind", "rec")) { m <- tryCatch(st17_metrics(fits, pr, vars), error = function(e) NULL); if (is.null(m)) next; res[[pr]] <- st17_summarise(m, r, q, vars, if (pr == "ind") "independent" else "reconciled", tag); if (pr == "ind") keep <- m }
  if (is.null(keep)) return(list(base = base, info = info, fail = "no finite predictions on the common test support"))
  list(base = base, info = info, res = res, diag = cbind(data.table(study = r, q = q), st17_diag(fits, vars)), raw = keep) }
chunk <- as.integer(Sys.getenv("P17_WORKERS", "6")) * 2L; parts <- split(studies, ceiling(seq_along(studies) / chunk)); allres <- list(); raws <- list()
for (s in parts) { o <- parallel::mclapply(s, function(r) tryCatch(one(r), error = function(e) list(base = list(study = r, q = q), fail = conditionMessage(e), diag = NULL)), mc.cores = as.integer(Sys.getenv("P17_WORKERS", "6")), mc.preschedule = FALSE)
  for (k in seq_along(o)) { allres[[s[k]]] <- o[[k]]; if (!is.null(o[[k]]$raw)) raws[[s[k]]] <- o[[k]]$raw }
  cat(length(allres), "of", length(studies), "studies done\n")
  g <- function(n) rbindlist(lapply(allres, function(o) rbindlist(lapply(o$res, `[[`, n), fill = TRUE)), fill = TRUE)
  if (any(sapply(allres, function(o) length(o$res) > 0))) { for (n in c("skill", "importance", "signed", "cancel", "contrasts")) fwrite(g(n), paste0(R17, "raw_", n, "_", tag, ".csv")) } }
elig <- rbindlist(lapply(allres, function(o) if (!is.null(o$info)) as.data.table(o$info) else data.table(study = o$base$study, q = q)), fill = TRUE); fwrite(elig, paste0(R17, "eligibility_", tag, ".csv"))
fail <- rbindlist(lapply(allres, function(o) if (!is.null(o$fail)) data.table(study = o$base$study, q = q, run = tag, reason = o$fail)), fill = TRUE); fwrite(fail, paste0(R17, "failures_", tag, ".csv")); fwrite(rbindlist(lapply(allres, function(o) o$diag), fill = TRUE), paste0(R17, "diagnostics_", tag, ".csv"))
saveRDS(raws, file.path(S, paste0("p17_raw_", tag, ".rds"))); cat("fitted:", length(raws), " failed:", nrow(fail), "\n"); if (nrow(fail)) print(fail[, .N, reason])
