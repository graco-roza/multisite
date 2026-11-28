source("docs/experimental/spatiotemporal/phase6_joint_model/scripts/common.R")
grid <- c(1e-4, 1e-2, 1, 100)
change <- function(sim, budget, abundance = FALSE) {
  p <- if (abundance) st5_input(sim$records, abundance = sim$abundance, env = sim$env) else
    st5_input(sim$records, incidence = sim$abundance > 0, env = sim$env)
  r <- st5_responses(p, st5_support(p, "change", budget = budget), TRUE, draws = 4L)
  list(p = p, z = st5_extract(r, if (abundance) "abundance" else "incidence"), r = r)
}
models <- function(key, p, z, mode = NULL, blocks = 3L, method = "temporal", site_blocks = NULL, group = TRUE) {
  out <- lapply(c(without_T = FALSE, with_T = TRUE), function(T) {
    m <- st6_process_model(T)
    v <- m$st5_validate(p, z, method, site_blocks, mode = if (is.null(mode)) "coherent" else mode, grid = grid, blocks = blocks)
    if (!nrow(v$scores)) return(NULL)
    im <- m$st5_importance(v)
    if (group) im <- rbind(im, m$st5_importance(v, "group"))
    label <- if (T) "with_T" else "without_T"
    list(data.frame(key, design = label, method, v$scores[names(v$scores) != "method"], row.names = NULL),
         data.frame(key, design = label, method, im[im$fold == "pooled", ], row.names = NULL))
  })
  list(scores = bind_rows(lapply(out, `[[`, 1)), importance = bind_rows(lapply(out, `[[`, 2)))
}
recovery <- rbind(expand.grid(scenario = "multiple", effect = c(.5, 1, 2), budget = c(32L, 128L, 384L), stringsAsFactors = FALSE),
                  expand.grid(scenario = c("expansion", "contraction"), effect = c(.5, 1, 2), budget = 128L, stringsAsFactors = FALSE),
                  data.frame(scenario = "null", effect = 1, budget = c(32L, 128L)),
                  data.frame(scenario = "numerical", effect = c(1, 2), budget = 32L))
swap <- data.frame(scenario = "reorganisation", effect = c(0, .5, 1), budget = NA_integer_)
tasks <- merge(rbind(recovery, swap), data.frame(rep = seq_len(reps)))
tasks <- tasks[order(tasks$rep), ]
res <- run_tasks(nrow(tasks), function(i) {
  k <- tasks[i, ]; key <- data.frame(scenario = k$scenario, effect = k$effect, budget = k$budget, replicate = k$rep)
  if (k$scenario == "reorganisation") {
    ro <- st6_reorganisation(26000 + k$rep, strength = k$effect)
    p <- st5_input(ro$records, incidence = ro$incidence, env = ro$env)
    fits <- lapply(c("partners", "random"), function(set) {
      su <- st5_support(p, "change", windows = lapply(ro$windows, function(w) list(w[[1]], w[[2]])), budget = 60L, seed = k$rep)
      if (set == "partners") for (j in seq_along(su)) su[[j]]$sets <- matrix(match(as.character(ro$partner), p$sites), ncol = 2)
      z <- st5_extract(st5_responses(p, su, TRUE, draws = 4L), "incidence")
      x <- models(cbind(key, set), p, z, blocks = 3L)
      y <- models(cbind(key, set), p, z, method = "spatial", site_blocks = ro$blocks)
      list(scores = rbind(x$scores, y$scores), importance = rbind(x$importance, y$importance))
    })
    return(list(swap_scores = bind_rows(lapply(fits, `[[`, "scores")), swap_importance = bind_rows(lapply(fits, `[[`, "importance"))))
  }
  # One seed per replicate: panels are identical across combination budgets.
  sim <- st5_simulate(36000 + k$rep, scenario = k$scenario, effect = k$effect)
  ab <- k$scenario == "numerical"
  h <- change(sim, k$budget, ab)
  out <- models(key, h$p, h$z)
  if (ab) {
    x <- models(key, h$p, st5_crossed_data(h$r), "crossed")
    out <- list(scores = rbind(out$scores, x$scores[names(out$scores)]),
                importance = rbind(cbind(out$importance, mode = "coherent"), cbind(x$importance, mode = "crossed")))
  } else out$importance$mode <- "coherent"
  signal <- NULL
  if (k$budget == 128L && k$scenario %in% c("multiple", "expansion", "contraction")) signal <- bind_rows(lapply(1:2, function(v) {
    # Common-random-number switch of one driver. Its variance bounds what that driver can explain.
    e <- rep(k$effect, 2); e[v] <- 0
    off <- change(st5_simulate(36000 + k$rep, scenario = k$scenario, effect = e), k$budget)$z$phi
    data.frame(key, driver = paste0("E", v), process = colnames(off), rms_signal = sqrt(colMeans((h$z$phi - off)^2, na.rm = TRUE)),
               sd_process = apply(h$z$phi, 2, sd, na.rm = TRUE), mean_events = colMeans(abs(h$z$phi) > 1e-12, na.rm = TRUE), row.names = NULL)
  }))
  list(scores = out$scores, importance = out$importance, signal = signal)
})
collect(res, "sim_process")
