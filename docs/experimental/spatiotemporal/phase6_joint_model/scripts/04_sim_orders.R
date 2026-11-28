source("docs/experimental/spatiotemporal/phase6_joint_model/scripts/common.R")
tasks <- expand.grid(q = c(3L, 4L, 6L), scenario = c("joint", "null"), rep = seq_len(reps), stringsAsFactors = FALSE)
res <- run_tasks(nrow(tasks), function(i) {
  k <- tasks[i, ]; key <- data.frame(scenario = k$scenario, replicate = k$rep)
  s <- st6_simulate(6000 + k$rep, k$scenario)
  p <- st5_input(s$records, incidence = s$incidence, env = s$env)
  cb <- st6_combinations(p, k$q, 600L, seed = k$rep)
  d <- st6_dissimilarity(p, cb$idx)
  cf <- st6_configuration(p, cb$idx)
  support <- data.frame(key, cb$counts, zero_sharing = as.vector(tapply(d[, "zeta"] == 0, cb$class, mean)[cb$counts$class]),
    mean_zeta = as.vector(tapply(d[, "zeta"], cb$class, mean)[cb$counts$class]),
    sd_y = as.vector(tapply(d[, "incidence"], cb$class, sd)[cb$counts$class]),
    mean_k = as.vector(tapply(cf$k, cb$class, mean)[cb$counts$class]), mean_m = as.vector(tapply(cf$m, cb$class, mean)[cb$counts$class]),
    pi_mixed = as.vector(tapply(cf$pi_mixed, cb$class, mean)[cb$counts$class]))
  out <- lapply(c("spatial", "temporal"), function(m) {
    # Order-q temporal combinations need at least q held-out dates, so blocks are wider at high order.
    v <- st6_validate(p, k$q, method = m, site_blocks = s$blocks, blocks = if (m == "spatial") 4L else if (k$q == 3L) 5L else 2L,
                      inner_blocks = if (m == "spatial") 4L else 2L, natural = FALSE, deviations = TRUE, seed = k$rep)
    im <- st6_importance(v)
    list(data.frame(key, v$scores), data.frame(key, im[im$fold == "pooled", ]))
  })
  list(support = support, scores = bind_rows(lapply(out, `[[`, 1)), importance = bind_rows(lapply(out, `[[`, 2)))
})
collect(res, "sim_orders")
