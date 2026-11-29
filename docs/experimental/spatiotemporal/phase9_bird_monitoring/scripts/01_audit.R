source("docs/experimental/spatiotemporal/phase9_bird_monitoring/scripts/common.R"); library(data.table)
b <- st9_panel(); ev <- as.data.table(b$events); ob <- as.data.table(b$observations); E <- b$env; a <- b$matrix
ok <- complete.cases(E); ev[, eligible := ok]; ev[, total := rowSums(a)]; ev[, richness := rowSums(a > 0)]
ev[, duration := (endHour * 60 + endMinute) - (startHour * 60 + startMinute)]; ev[, doy := as.integer(format(date, "%j"))]
inner <- ob[, .(inner = sum(innerCount), outer = sum(outerCount)), eventId]; ev <- merge(ev, inner, by = "eventId", all.x = TRUE, sort = FALSE)
write9(data.frame(item = c("surveys in survey table (rows)", "route-years repeated and dropped", "surveys with observation records", "all species recorded", "routes", "years",
  "surveys with a bird record of zero total", "eligible surveys (complete predictors)", "eligible routes", "eligible species with a record", "eligible zero-total surveys", "routes with 1 eligible year", "routes with >=8 eligible years", "routes with all 20 years"),
  value = c(nrow(fread(file.path(birds9, "Finnish_fixed_routes_20261124_Caio.csv"))), nrow(b$duplicated), nrow(ev), ncol(a), uniqueN(ev$routeId), uniqueN(ev$year), sum(ev$total == 0), sum(ok), uniqueN(ev$routeId[ok]),
    sum(colSums(a[ok, , drop = FALSE] > 0) > 0), sum(ev$total[ok] == 0), sum(ev[eligible == TRUE, .N, routeId]$N == 1), sum(ev[eligible == TRUE, .N, routeId]$N >= 8), sum(ev[eligible == TRUE, .N, routeId]$N == 20))), "audit_counts")
yr <- ev[, .(surveys = .N, eligible = sum(eligible), routes = uniqueN(routeId), richness = mean(richness), total = mean(total), linelength = mean(linelength), duration = mean(duration, na.rm = TRUE), doy = mean(doy)), year][order(year)]
rts <- split(ev[eligible == TRUE]$routeId, ev[eligible == TRUE]$year)
yr[, `:=`(entering = c(NA, sapply(2:.N, function(i) length(setdiff(rts[[i]], rts[[i - 1]])))), leaving = c(NA, sapply(2:.N, function(i) length(setdiff(rts[[i - 1]], rts[[i]])))),
  matched_with_previous = c(NA, sapply(2:.N, function(i) length(intersect(rts[[i]], rts[[i - 1]])))), first_seen = sapply(seq_len(.N), function(i) length(setdiff(rts[[i]], unlist(rts[seq_len(i - 1)])))))]
write9(yr, "audit_years")
miss <- rbind(data.table(variable = colnames(E), missing = colMeans(is.na(E)), n_missing = colSums(is.na(E))), data.table(variable = "any predictor", missing = mean(!ok), n_missing = sum(!ok)))
write9(miss, "audit_missing"); write9(ev[, .(missing_surveys = sum(!eligible), surveys = .N), year][order(year)], "audit_missing_by_year")
eff <- ev[eligible == TRUE]; f <- function(x, y) c(spearman = cor(x, y, method = "spearman", use = "complete.obs"))
write9(data.table(effort = c("line length (m)", "survey duration (min)", "day of year", "start hour", "year"), total_abundance = c(f(eff$linelength, eff$total), f(eff$duration, eff$total), f(eff$doy, eff$total), f(eff$startHour, eff$total), f(eff$year, eff$total)),
  richness = c(f(eff$linelength, eff$richness), f(eff$duration, eff$richness), f(eff$doy, eff$richness), f(eff$startHour, eff$richness), f(eff$year, eff$richness))), "audit_effort")
write9(data.table(quantity = c("line length", "duration (min)", "day of year", "inner share of individuals", "total individuals", "richness", "linelength outside 5-7 km"), min = NA_real_,
  q05 = NA_real_, median = NA_real_, q95 = NA_real_, max = NA_real_)[, `:=`(min = c(min(eff$linelength), min(eff$duration, na.rm = TRUE), min(eff$doy), min(eff$inner / eff$total, na.rm = TRUE), min(eff$total), min(eff$richness), NA),
  q05 = c(quantile(eff$linelength, .05), quantile(eff$duration, .05, na.rm = TRUE), quantile(eff$doy, .05), quantile(eff$inner / eff$total, .05, na.rm = TRUE), quantile(eff$total, .05), quantile(eff$richness, .05), NA),
  median = c(median(eff$linelength), median(eff$duration, na.rm = TRUE), median(eff$doy), median(eff$inner / eff$total, na.rm = TRUE), median(eff$total), median(eff$richness), NA),
  q95 = c(quantile(eff$linelength, .95), quantile(eff$duration, .95, na.rm = TRUE), quantile(eff$doy, .95), quantile(eff$inner / eff$total, .95, na.rm = TRUE), quantile(eff$total, .95), quantile(eff$richness, .95), NA),
  max = c(max(eff$linelength), max(eff$duration, na.rm = TRUE), max(eff$doy), max(eff$inner / eff$total, na.rm = TRUE), max(eff$total), max(eff$richness), mean(eff$linelength < 5000 | eff$linelength > 7000)))], "audit_effort_distribution")
Ee <- E[ok, ]; dist <- data.table(variable = colnames(Ee), mean = colMeans(Ee), sd = apply(Ee, 2, sd), min = apply(Ee, 2, min), q05 = apply(Ee, 2, quantile, .05), median = apply(Ee, 2, median), q95 = apply(Ee, 2, quantile, .95), max = apply(Ee, 2, max))
write9(dist, "audit_predictors"); r <- cor(Ee); r2 <- cor(Ee, method = "spearman")
write9(data.table(variable = colnames(r), r), "audit_correlation"); write9(data.table(variable = colnames(r2), r2), "audit_correlation_spearman")
write9(data.table(variable = colnames(Ee), vif = diag(solve(r))), "audit_vif")
# Within-route versus between-route variance of each predictor (how much is spatial, how much temporal).
d <- as.data.table(Ee)[, route := ev$routeId[ok]]; write9(rbindlist(lapply(colnames(Ee), function(v) { w <- d[, .(m = mean(get(v)), s = var(get(v))), route]; data.table(variable = v, between_route_share = var(w$m) / var(d[[v]]), within_route_share = 1 - var(w$m) / var(d[[v]])) })), "audit_variance")
write9(rbind(data.table(variable = "latitude", min = min(b$coords$lat), median = median(b$coords$lat), max = max(b$coords$lat)), data.table(variable = "longitude", min = min(b$coords$lon), median = median(b$coords$lon), max = max(b$coords$lon))), "audit_coordinates")
# Within-route temporal trends of predictors
write9(rbindlist(lapply(colnames(Ee), function(v) { d2 <- data.table(y = Ee[, v], year = ev$year[ok], route = ev$routeId[ok]); m <- lm(y ~ year + factor(route), d2); data.table(variable = v, slope_per_year = coef(m)["year"], sd = sd(Ee[, v])) })), "audit_trends")
print(fread(file.path(root9, "results/audit_counts.csv"))); print(yr); print(miss); print(dist); print(round(r, 2))
