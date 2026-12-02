# Sensitivity set: consistently sampled sites = sites sampled in at least CONSIST (75%) of the years in which the programme was sampled within each window (pre and post).
# Recomputes the annual local and spatial metrics and the all-pairs change inside the windows for this stricter set, using the same functions as 01_metrics.R.
CONSIST <- 0.75
source("dev/case_studies/tream_haase2023/00_common.R")
one <- function(g) {
  long <- cm[programme == g]; yrs <- sort(unique(long$year)); w <- min(WMAX, BREAK - min(yrs), max(yrs) - BREAK + 1L); if (w < 1) return(NULL)
  pre <- (BREAK - w):(BREAK - 1L); post <- BREAK:(BREAK + w - 1L); ypre <- intersect(yrs, pre); ypost <- intersect(yrs, post); if (!length(ypre) || !length(ypost)) return(NULL)
  f <- function(yy) long[year %in% yy, .(f = uniqueN(year) / length(yy)), by = site][f >= CONSIST, site]
  S <- sort(intersect(f(ypre), f(ypost)))
  out <- list(info = data.table(programme = g, consistent_sites = length(S), consistent_threshold = CONSIST))
  if (!length(S)) { cat(sprintf("%-14s consistent sites 0\n", g)); return(out) }
  W <- as.data.frame(dcast(long, site + year ~ fam, value.var = "abundance", fill = 0)); W <- W[, c("site", "year", names(which(colSums(W[, -(1:2), drop = FALSE]) > 0)))]
  out$local <- long[site %in% S, .(richness = .N, abundance = sum(abundance)), by = .(site, year)][, .(programme = g, set = "consistent", n_sites = .N, richness = mean(richness), abundance = mean(abundance), log_abundance = mean(log(abundance))), by = year]
  p <- .st_input(W, NULL, "site", "year", TRUE)$p
  if (length(S) >= 2L) {
    sp <- spatial_by_year(p, S, "consistent"); if (!is.null(sp) && nrow(sp)) out$spatial <- cbind(programme = g, sp)
    win <- list(); sub <- W[W$site %in% S, ]
    for (m in c("incidence", "relative")) for (wn in c("pre", "post")) {
      wy <- if (wn == "pre") ypre else ypost; sw <- sub[sub$year %in% wy, ]; if (length(unique(sw$year)) < 2L) next
      lags <- sort(unique(round(as.vector(dist(sort(unique(sw$year)))), 8))); r <- tryCatch(decompose(sw, lags, m), error = function(e) NULL); if (is.null(r)) next
      o <- r$overall; win[[paste(wn, m)]] <- data.frame(programme = g, set = "consistent", metric = m, window = wn, sampled_years = length(unique(sw$year)), date_pairs = nrow(r$contrasts), combinations = o$combinations, mean_lag = o$lag, o[, c("H", "F", "N", "A", "K", "C")])
    }
    if (length(win)) out$window <- rbindlist(win)
  }
  cat(sprintf("%-14s consistent sites %4d\n", g, length(S))); out
}
res <- lapply(progs, function(g) tryCatch(one(g), error = function(e) { cat(g, "FAILED:", conditionMessage(e), "\n"); NULL }))
st <- function(k) rbindlist(lapply(res, `[[`, k), fill = TRUE); sfx <- if (length(args)) "_test" else ""
for (k in c("info", "local", "spatial", "window")) fwrite(st(k), file.path(OUT, paste0("consistent_", c(info = "sites", local = "annual_local", spatial = "annual_spatial", window = "window_change_allpairs")[[k]], sfx, ".csv")))
