source("docs/experimental/spatiotemporal/phase6_joint_model/scripts/common.R")
tasks <- expand.grid(scenario = c("spatial", "temporal", "joint", "null"), rep = seq_len(reps), stringsAsFactors = FALSE)
res <- run_tasks(nrow(tasks), function(i) {
  k <- tasks[i, ]
  s <- st6_simulate(6000 + k$rep, k$scenario)
  p <- st5_input(s$records, incidence = s$incidence, env = s$env)
  out <- lapply(c("spatial", "temporal", "forward"), function(m) {
    v <- st6_validate(p, 2, method = m, site_blocks = s$blocks, blocks = if (m == "spatial") 4L else 5L,
                      inner_blocks = 4L, deviations = TRUE, seed = k$rep)
    im <- st6_importance(v)
    list(scores = data.frame(scenario = k$scenario, replicate = k$rep, v$scores),
         importance = data.frame(scenario = k$scenario, replicate = k$rep, im[im$fold == "pooled", ]))
  })
  list(scores = bind_rows(lapply(out, `[[`, "scores")), importance = bind_rows(lapply(out, `[[`, "importance")))
})
collect(res, "sim_joint")
