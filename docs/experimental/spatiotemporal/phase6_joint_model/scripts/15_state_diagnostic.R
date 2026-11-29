source("docs/experimental/spatiotemporal/phase6_joint_model/scripts/common.R")
library(data.table)
# Development seeds only. Why local amplitudes miss at strong effects: calibration by transition beside
# the share of absent sites among expanding taxa and of occupied sites among contracting taxa.
res <- run_tasks(16L, function(i) {
  r <- (i - 1L) %% 8L + 1L; eff <- c(1, 2)[(i - 1L) %/% 8L + 1L]
  s <- st5_simulate(97500 + r, scenario = "multiple", effect = eff)
  p <- st5_input(s$records, incidence = s$abundance > 0, env = s$env); z <- st6_local_data(p)
  .st6_seeded(7 + r, or <- st6_oracle_local(s, eff, c(2, 5, 12, 15, 22, 27), 60L))
  at <- match(paste(or$site, or$initial), paste(unlist(z$rows$sites), z$rows$initial))
  cal <- bind_rows(lapply(c("temporal", "forward"), function(m) { ix <- st5_folds(z, m, 3L)
    bind_rows(lapply(st6_local_validate(p, z, m)$folds, function(d) {
      te <- ix[[d$label]]$test; h <- st6_local_predict(st6_local_fit(d$tr, d$a, d$lambda, d$spline), d$b)$phi
      k <- which(te %in% at); o <- or[match(te[k], at), ]
      data.frame(effect = eff, method = m, initial = z$rows$initial[te[k]], expansion = h[k, "expansion"], contraction = h[k, "contraction"], o_expansion = o$expansion, o_contraction = o$contraction) })) }))
  X <- s$abundance > 0; g <- rep(1:5, length.out = ncol(X)); n <- nrow(s$xy)
  pool <- bind_rows(lapply(c(1, 5, 10, 15, 20, 25, 30), function(t) { j <- (t - 1) * n + seq_len(n)
    data.frame(effect = eff, replicate = r, time = t, absent_expanding = mean(!X[j, g == 1]), occupied_contracting = mean(X[j, g == 2])) }))
  list(calibration = cal, pool = pool)
})
d <- rbindlist(lapply(res, `[[`, "calibration"))
write_result(d[, .(rows = .N, slope_expansion = coef(lm(o_expansion ~ expansion))[2], slope_contraction = coef(lm(o_contraction ~ contraction))[2],
  expansion = mean(expansion), truth_expansion = mean(o_expansion), contraction = mean(contraction), truth_contraction = mean(o_contraction)), by = .(effect, method, initial)], "state_calibration")
write_result(rbindlist(lapply(res, `[[`, "pool"))[, .(absent_expanding = mean(absent_expanding), occupied_contracting = mean(occupied_contracting)), by = .(effect, time)], "state_pool")
