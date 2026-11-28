source("docs/experimental/spatiotemporal/phase6_joint_model/scripts/common.R")
cfg <- rbind(data.frame(scheme = "none", rate = 0), expand.grid(scheme = c("random", "network", "environment"), rate = c(.25, .5), stringsAsFactors = FALSE))
tasks <- merge(cfg, data.frame(rep = seq_len(reps)))
res <- run_tasks(nrow(tasks), function(i) {
  k <- tasks[i, ]; key <- data.frame(scheme = k$scheme, rate = k$rate, replicate = k$rep)
  s <- st6_simulate(16000 + k$rep, "joint", irregular = TRUE)
  rec <- if (k$rate > 0) st5_missing(s, k$rate, k$scheme, 500 + k$rep) else s$records
  p <- st5_input(rec, incidence = s$incidence, env = s$env)
  el <- st6_eligibility(p, st6_combinations(p, 2, exhaustive = TRUE))
  # Communities reachable by the previous matched consecutive-date analysis and by complete panels.
  ch <- st5_eligibility(p, st5_support(p, "change", budget = 200L))
  full <- rowSums(is.na(p$index)) == 0
  cover <- data.frame(key, el, lag_values = length(unique(round(diff(p$times), 6))), matched_fraction = ch$eligible_observation_fraction,
                      balanced_fraction = sum(full) * length(p$times) / nrow(p$x))
  out <- lapply(c("spatial", "temporal"), function(m) {
    v <- st6_validate(p, 2, method = m, site_blocks = s$blocks, blocks = if (m == "spatial") 4L else 5L,
                      inner_blocks = 4L, natural = FALSE, seed = k$rep)
    im <- st6_importance(v)
    list(data.frame(key, v$scores), data.frame(key, im[im$fold == "pooled", ]))
  })
  list(coverage = cover, scores = bind_rows(lapply(out, `[[`, 1)), importance = bind_rows(lapply(out, `[[`, 2)))
})
collect(res, "sim_irregular")
