# Paired pre/post-2010 comparison of gross homogenisation (H), gross differentiation (F), gross change (A = H + F), net change (N = F - H) and compensation (C = cancelled share of A),
# order 2, finest consistent taxonomic resolution (TAXRES=finest). Identical temporal lags and the same site combinations in both periods:
#   * lags: only lags (differences between two sampled years) that occur inside both windows, each lag weighted equally, each pair of dates within a lag weighted equally;
#   * site combinations: one fixed list of site pairs per programme and site set (all pairs, or a reproducible random 5,000 when there are more); for each lag only the pairs that were sampled at
#     both dates of at least one pair of dates in the pre window AND in the post window are used, in both windows.
# The four-part accounting is the package's `.zst_account()` (the engine behind `st_transitions()`); H, F, N, A, K, C are derived as in `st_decompose()`. Descriptive only.
Sys.setenv(TAXRES = Sys.getenv("TAXRES", "finest")); CONSIST <- 0.75; PAIRS <- 5000L
source("dev/case_studies/tream_haase2023/00_common.R"); stopifnot(TAX == "finest")
suppressMessages({library(ggplot2)})
pairs_fixed <- function(n) { if (n < 2L) return(matrix(integer(), 0, 2)); if (choose(n, 2) <= PAIRS) return(t(combn(n, 2))); set.seed(1); z <- t(combn(n, 2)); z[sort(sample.int(nrow(z), PAIRS)), , drop = FALSE] }
paired <- function(p, sites, ypre, ypost, metric) {
  si <- match(sites, p$sites); pr <- pairs_fixed(length(si)); if (!nrow(pr)) return(list(status = "fewer than 2 sites"))
  x <- if (metric == "incidence") p$x + 0 else p$a; tm <- p$times
  dp <- rbindlist(lapply(c("pre", "post"), function(wn) { t <- match(if (wn == "pre") ypre else ypost, tm); t <- t[!is.na(t)]; if (length(t) < 2L) return(NULL)
    z <- as.data.table(t(combn(sort(t), 2))); setnames(z, c("i", "j")); z[, `:=`(window = wn, lag = tm[j] - tm[i])] }))
  if (is.null(dp) || !all(c("pre", "post") %in% dp$window)) return(list(status = "fewer than 2 sampled years in a window"))
  av <- lapply(seq_len(nrow(dp)), function(r) { a1 <- p$index[si[pr[, 1]], dp$i[r]]; a2 <- p$index[si[pr[, 2]], dp$i[r]]; b1 <- p$index[si[pr[, 1]], dp$j[r]]; b2 <- p$index[si[pr[, 2]], dp$j[r]]; !is.na(a1) & !is.na(a2) & !is.na(b1) & !is.na(b2) })
  dp[, n_ok := vapply(av, sum, 0L)]; lags_ok <- dp[n_ok > 0, .(has = uniqueN(window)), by = lag][has == 2L, lag]; if (!length(lags_ok)) return(list(status = "no lag with sampled site pairs in both windows"))
  rows <- list(); used_pairs <- c()
  for (l in lags_ok) {
    k <- which(dp$lag == l & dp$n_ok > 0); E <- Reduce(`&`, lapply(c("pre", "post"), function(wn) Reduce(`|`, av[k[dp$window[k] == wn]])))
    if (!any(E)) next
    for (r in k) { ok <- av[[r]] & E; if (!any(ok)) next
      A <- cbind(p$index[si[pr[ok, 1]], dp$i[r]], p$index[si[pr[ok, 2]], dp$i[r]]); B <- cbind(p$index[si[pr[ok, 1]], dp$j[r]], p$index[si[pr[ok, 2]], dp$j[r]])
      f <- .zst_account(x, A, B, metric)$four; rows[[length(rows) + 1L]] <- data.table(window = dp$window[r], lag = l, pairs = sum(ok), H = -mean(f[, 1] + f[, 3]), F = mean(f[, 2] + f[, 4])) }
    used_pairs <- c(used_pairs, sum(E)) }
  if (!length(rows)) return(list(status = "no comparable site pairs")); rows <- rbindlist(rows)
  byl <- rows[, .(H = mean(H), F = mean(F), date_pairs = .N, pairs = mean(pairs)), by = .(window, lag)]; common <- byl[, .(n = uniqueN(window)), by = lag][n == 2L, lag]; byl <- byl[lag %in% common]
  if (!length(common)) return(list(status = "no lag in both windows after pairing"))
  w <- byl[, .(H = mean(H), F = mean(F), lags = .N, date_pairs = sum(date_pairs), pairs_per_date_pair = mean(pairs)), by = window]; w[, `:=`(N = F - H, A = F + H)]; w[, `:=`(K = A - abs(N), C = ifelse(A > 1e-12, (A - abs(N)) / A, NA_real_))]
  list(status = "ok", w = w, lags = sort(common), pairs_fixed = nrow(pr), pairs_common = mean(used_pairs))
}
one <- function(g) {
  long <- cm[programme == g]; yrs <- sort(unique(long$year)); w <- min(WMAX, BREAK - min(yrs), max(yrs) - BREAK + 1L); res <- list()
  base <- data.table(programme = g, window_years = w)
  if (w < 1) return(list(elig = cbind(base, set = NA, metric = NA, status = "not sampled on both sides of 2010")))
  pre <- (BREAK - w):(BREAK - 1L); post <- BREAK:(BREAK + w - 1L); ypre <- intersect(yrs, pre); ypost <- intersect(yrs, post)
  if (!length(ypre) || !length(ypost)) return(list(elig = cbind(base, set = NA, metric = NA, status = "no sampled year in a window")))
  fq <- function(yy) long[year %in% yy, .(f = uniqueN(year) / length(yy)), by = site][f >= CONSIST, site]
  core <- intersect(unique(long[year %in% ypre, site]), unique(long[year %in% ypost, site])); cons <- sort(intersect(fq(ypre), fq(ypost)))
  W <- as.data.frame(dcast(long, site + year ~ fam, value.var = "abundance", fill = 0)); W <- W[, c("site", "year", names(which(colSums(W[, -(1:2), drop = FALSE]) > 0)))]; p <- .st_input(W, NULL, "site", "year", TRUE)$p
  out <- list(); el <- list()
  for (s in c("core", "consistent")) for (m in c("incidence", "relative")) {
    S <- if (s == "core") core else cons; r <- if (length(S) < 2L) list(status = "fewer than 2 sites") else paired(p, S, ypre, ypost, m)
    el[[length(el) + 1L]] <- data.table(programme = g, window_years = w, set = s, metric = m, sites = length(S), status = r$status, lags = if (r$status == "ok") paste(r$lags, collapse = ",") else NA_character_, n_lags = if (r$status == "ok") length(r$lags) else NA_integer_,
      site_pairs_fixed = if (r$status == "ok") r$pairs_fixed else NA, site_pairs_common_per_lag = if (r$status == "ok") r$pairs_common else NA)
    if (r$status == "ok") { z <- r$w; v <- function(q, wn) z[window == wn][[q]]
      out[[length(out) + 1L]] <- data.table(programme = g, set = s, metric = m, sites = length(S), n_lags = length(r$lags), lags = paste(r$lags, collapse = ","), date_pairs_pre = v("date_pairs", "pre"), date_pairs_post = v("date_pairs", "post"),
        pairs_per_date_pair_pre = v("pairs_per_date_pair", "pre"), pairs_per_date_pair_post = v("pairs_per_date_pair", "post"),
        H_pre = v("H", "pre"), H_post = v("H", "post"), F_pre = v("F", "pre"), F_post = v("F", "post"), A_pre = v("A", "pre"), A_post = v("A", "post"), N_pre = v("N", "pre"), N_post = v("N", "post"), K_pre = v("K", "pre"), K_post = v("K", "post"), C_pre = v("C", "pre"), C_post = v("C", "post")) } }
  cat(sprintf("%-14s core %4d consistent %4d | ok: %d of 4\n", g, length(core), length(cons), length(out))); list(res = rbindlist(out), elig = rbindlist(el))
}
res <- lapply(progs, function(g) tryCatch(one(g), error = function(e) { cat(g, "FAILED:", conditionMessage(e), "\n"); NULL }))
elig <- rbindlist(lapply(res, `[[`, "elig"), fill = TRUE); pp <- rbindlist(lapply(res, `[[`, "res"), fill = TRUE)
for (q in c("H", "F", "A", "N", "K", "C")) pp[, (paste0(q, "_diff")) := get(paste0(q, "_post")) - get(paste0(q, "_pre"))]
fwrite(elig, file.path(OUT, "paired_prepost_eligibility.csv")); fwrite(pp, file.path(OUT, "paired_prepost_by_programme.csv"))
qs <- c(H = "homogenisation (H)", F = "differentiation (F)", A = "gross change (A)", N = "net change (N)", C = "compensation (C)")
sm <- rbindlist(lapply(names(qs), function(q) pp[, { d <- get(paste0(q, "_diff")); .(quantity = q, programmes = sum(is.finite(d)), median_pre = median(get(paste0(q, "_pre"))), median_post = median(get(paste0(q, "_post"))), median_difference = median(d),
  n_increase = sum(d > 1e-12), n_decrease = sum(d < -1e-12), n_unchanged = sum(abs(d) <= 1e-12)) }, by = .(set, metric)]))
fwrite(sm, file.path(OUT, "paired_prepost_summary.csv")); print(sm[order(set, metric, match(quantity, names(qs)))], digits = 3)
# paired plots: one figure per site set and abundance treatment; a line per programme from pre to post, colour = direction, thick line = median
for (s in c("core", "consistent")) for (m in c("incidence", "relative")) {
  mc <- paste0(rep(names(qs), each = 2), c("_pre", "_post")); d <- melt(pp[set == s & metric == m, c("programme", "sites", mc), with = FALSE], id.vars = c("programme", "sites"))
  if (!nrow(d)) next; d[, `:=`(quantity = sub("_(pre|post)$", "", variable), period = sub("^.*_", "", variable))]; d[, period := factor(period, c("pre", "post"), c("Before 2010", "From 2010"))]
  dd <- dcast(d, programme + quantity ~ period, value.var = "value"); dd[, dir := fifelse(`From 2010` > `Before 2010` + 1e-12, "increase", fifelse(`From 2010` < `Before 2010` - 1e-12, "decrease", "unchanged"))]; d <- merge(d, dd[, .(programme, quantity, dir)], by = c("programme", "quantity"))
  med <- d[, .(value = median(value)), by = .(quantity, period)]; d[, quantity := factor(quantity, names(qs), qs)]; med[, quantity := factor(quantity, names(qs), qs)]
  cnt <- dd[, .(lab = sprintf("%d up, %d down", sum(dir == "increase"), sum(dir == "decrease"))), by = quantity]; cnt[, quantity := factor(quantity, names(qs), qs)]
  g <- ggplot(d, aes(period, value, group = programme)) + geom_line(aes(colour = dir), alpha = 0.55, linewidth = 0.5) + geom_point(aes(colour = dir), size = 1.2, alpha = 0.7) +
    geom_line(data = med, aes(period, value, group = 1), inherit.aes = FALSE, colour = "black", linewidth = 1.2) + geom_point(data = med, aes(period, value), inherit.aes = FALSE, colour = "black", size = 2.4) + geom_text(data = cnt, aes(x = 1.5, y = Inf, label = lab), inherit.aes = FALSE, vjust = 1.4, size = 3, colour = "grey25") +
    scale_colour_manual(values = c(increase = "#0072B2", decrease = "#D55E00", unchanged = "grey60"), name = NULL) + facet_wrap(~ quantity, scales = "free_y", nrow = 1) +
    labs(x = NULL, y = NULL, title = sprintf("Before and after 2010, %s, %s sites (n = %d programmes; finest consistent resolution, order 2)", if (m == "incidence") "incidence" else "relative abundance", s, uniqueN(d$programme)), caption = "Identical lags and site pairs in both periods. Black: median. Descriptive; one line per programme.") +
    theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"), legend.position = "bottom", plot.title = element_text(size = 10.5))
  ggsave(file.path(OUT, "figures", sprintf("paired_prepost_%s_%s.png", m, s)), g, width = 13, height = 4.6, dpi = 200)
}
