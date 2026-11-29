# Sensitivity: surveys inside the central 90% of survey dates (day of year 152-175), because date correlates with counts and richness (audit_effort.csv).
source("docs/experimental/spatiotemporal/phase9_bird_monitoring/scripts/common.R"); library(data.table)
b <- st9_panel(); ch <- read9("budget_choice"); Bd <- ch$budget[ch$kind == "dynamic"]
doy <- as.integer(format(b$events$date, "%j")); keep <- complete.cases(b$env) & doy >= 152 & doy <= 175; cat("surveys", sum(keep), "of", sum(complete.cases(b$env)), "\n")
s <- st9_input(b, keep); p <- s$p
out <- rbindlist(lapply(c(2L, 4L, 6L), function(q) rbindlist(lapply(c("incidence", "relative"), function(m) {
  zs <- st8_data(p, q, "spatial", m, Bd, seed = 811); d <- data.table(initial = zs$rows$initial, D = zs$y)[, .(D = mean(D)), initial]; fit <- lm(D ~ initial, d); ci <- confint(fit)["initial", ]
  zc <- st8_data(p, q, "change", m, Bd, lag = 1, seed = 811); delta <- data.table(initial = zc$rows$initial, delta = zc$y - zc$baseline, zc$phi)[, lapply(.SD, mean, na.rm = TRUE), initial]
  data.table(q, metric = m, surveys = nrow(p$x), network_slope = coef(fit)["initial"], lo = ci[1], hi = ci[2], matched_mean_delta = mean(delta$delta), matched_se = sd(delta$delta) / sqrt(nrow(delta)),
    loss_hom = mean(delta$loss_hom), loss_dif = mean(delta$loss_dif), gain_hom = mean(delta$gain_hom), gain_dif = mean(delta$gain_dif)) }))))
write9(out, "sensitivity_date_window"); print(out)
