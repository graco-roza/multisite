# Descriptive pre/post-2010 comparison from the 01_metrics.R tables. No tests. Each programme uses its own equal-length windows and the same (core) sites on both sides.
suppressMessages(library(data.table)); TAX <- Sys.getenv("TAXRES", "family"); R <- paste0("dev/case_studies/tream_haase2023/results_", TAX); UNIT <- if (TAX == "family") "families" else "taxa"
cov <- fread(file.path(R, "coverage_table.csv")); loc <- fread(file.path(R, "annual_local.csv")); sp <- fread(file.path(R, "annual_spatial.csv"))
tj <- fread(file.path(R, "annual_change_lag1.csv")); wn <- fread(file.path(R, "window_change_allpairs.csv"))
cv <- cov[window_years >= 1 & core_sites > 0, .(programme, w = window_years)]; cv[, `:=`(pre0 = 2010L - w, pre1 = 2009L, post0 = 2010L, post1 = 2009L + w)]
tag <- function(d) { d <- merge(d, cv, by = "programme"); d[, window := fifelse(year >= pre0 & year <= pre1, "pre", fifelse(year >= post0 & year <= post1, "post", NA_character_))]; d[!is.na(window)] }
wide <- function(d, keys, vals) { m <- d[, lapply(.SD, mean, na.rm = TRUE), by = c(keys, "window"), .SDcols = vals]; n <- d[, .(years = .N), by = c(keys, "window")]; m <- merge(m, n, by = c(keys, "window"))
  out <- dcast(m, as.formula(paste(paste(keys, collapse = "+"), "~ window")), value.var = c(vals, "years")); out }
# local richness and abundance, and spatial dissimilarity (order 2): mean of the annual means in each window
a <- tag(merge(loc, sp[, .(programme, set, year, zeta_norm_incidence, dissim_incidence, dissim_relative, lczd_max, lczd_cv)], by = c("programme", "set", "year"), all.x = TRUE))
vals <- c("richness", "abundance", "log_abundance", "zeta_norm_incidence", "dissim_incidence", "dissim_relative", "lczd_max", "lczd_cv")
lp <- tag(loc)[, lapply(.SD, mean, na.rm = TRUE), by = .(programme, set, window), .SDcols = c("richness", "abundance", "log_abundance")]
sp2 <- tag(sp)[, lapply(.SD, mean, na.rm = TRUE), by = .(programme, set, window), .SDcols = c("zeta_norm_incidence", "dissim_incidence", "dissim_relative", "lczd_max", "lczd_cv")]
yl <- tag(loc)[, .(years_sampled = .N / uniqueN(set) * 0 + uniqueN(year), mean_sites_per_year = mean(n_sites)), by = .(programme, set, window)]
ys <- tag(sp)[, .(years_with_pairs = uniqueN(year), mean_pairs_per_year = mean(pairs)), by = .(programme, set, window)]
m <- Reduce(function(x, y) merge(x, y, by = c("programme", "set", "window"), all = TRUE), list(lp, sp2, yl, ys))
long <- melt(m, id.vars = c("programme", "set", "window"), variable.name = "metric"); cmp <- dcast(long, programme + set + metric ~ window, value.var = "value")
cmp[, `:=`(difference = post - pre, relative_change = fifelse(abs(pre) > 0, (post - pre) / pre, NA_real_))]
fwrite(cmp[!metric %in% c("years_sampled", "mean_sites_per_year", "years_with_pairs", "mean_pairs_per_year")], file.path(R, "prepost_local_spatial.csv"))
fwrite(cmp[metric %in% c("years_sampled", "mean_sites_per_year", "years_with_pairs", "mean_pairs_per_year")], file.path(R, "prepost_sampling_effort.csv"))
# regional change: all pairs of dates inside each window (core sites), and consecutive-year transitions whose two years lie inside the window
wl <- melt(wn, id.vars = c("programme", "set", "metric", "window"), measure.vars = c("H", "F", "N", "A", "K", "C", "mean_lag", "date_pairs", "combinations", "sampled_years"), variable.name = "quantity")
wc <- dcast(wl, programme + set + metric + quantity ~ window, value.var = "value"); wc[, `:=`(difference = post - pre, relative_change = fifelse(abs(pre) > 0, (post - pre) / pre, NA_real_))]
fwrite(wc, file.path(R, "prepost_change_allpairs.csv"))
t1 <- merge(tj[set == "core"], cv, by = "programme"); t1[, window := fifelse(initial >= pre0 & final <= pre1, "pre", fifelse(initial >= post0 & final <= post1, "post", NA_character_))]; t1 <- t1[!is.na(window)]
t1m <- t1[, c(lapply(.SD, mean, na.rm = TRUE), list(transitions = .N, combinations = sum(combinations))), by = .(programme, metric, window), .SDcols = c("H", "F", "N", "A", "K", "C")]
t1l <- melt(t1m, id.vars = c("programme", "metric", "window"), variable.name = "quantity"); t1c <- dcast(t1l, programme + metric + quantity ~ window, value.var = "value"); t1c[, `:=`(difference = post - pre, relative_change = fifelse(abs(pre) > 0, (post - pre) / pre, NA_real_))]
fwrite(t1c, file.path(R, "prepost_change_lag1.csv"))
# one row per programme: local versus regional
g <- function(d, q, m = "incidence", cl = "quantity") d[get(cl) == q & (is.na(m) | metric == m)]
one <- cov[, .(programme, sites, core_sites, window_years, window_pre, window_post)]
pick <- function(d, key, nm, filt) { z <- d[eval(filt)]; z <- z[, .(programme, pre, post, difference)]; setnames(z, c("pre", "post", "difference"), paste0(nm, c("_pre", "_post", "_diff"))); z }
one <- Reduce(function(x, y) merge(x, y, by = "programme", all.x = TRUE), list(one,
  pick(cmp, "m", "richness", quote(set == "core" & metric == "richness")), pick(cmp, "m", "abundance", quote(set == "core" & metric == "abundance")),
  pick(cmp, "m", "dissim_incidence", quote(set == "core" & metric == "dissim_incidence")), pick(cmp, "m", "dissim_relative", quote(set == "core" & metric == "dissim_relative")),
  pick(wc, "m", "gross", quote(set == "core" & metric == "incidence" & quantity == "A")), pick(wc, "m", "net", quote(set == "core" & metric == "incidence" & quantity == "N")), pick(wc, "m", "cancelled", quote(set == "core" & metric == "incidence" & quantity == "C")),
  pick(wc, "m", "homogenisation", quote(set == "core" & metric == "incidence" & quantity == "H")), pick(wc, "m", "differentiation", quote(set == "core" & metric == "incidence" & quantity == "F"))))
one[, `:=`(richness_rel_diff = richness_diff / richness_pre, abundance_rel_diff = abundance_diff / abundance_pre)]
fwrite(one, file.path(R, "prepost_one_row_per_programme.csv")); cat("programmes with a pre/post comparison of local metrics:", sum(!is.na(one$richness_diff)), "| of spatial dissimilarity:", sum(!is.na(one$dissim_incidence_diff)), "| of change:", sum(!is.na(one$gross_diff)), "\n")
print(one[!is.na(richness_diff), .(programme, sites = core_sites, rich = round(richness_rel_diff, 3), abund = round(abundance_rel_diff, 3), dD_inc = round(dissim_incidence_diff, 3), dD_rel = round(dissim_relative_diff, 3), A_pre = round(gross_pre, 3), A_post = round(gross_post, 3), N_pre = round(net_pre, 4), N_post = round(net_post, 4), C_pre = round(cancelled_pre, 3), C_post = round(cancelled_post, 3))][order(-sites)], nrows = 100)
