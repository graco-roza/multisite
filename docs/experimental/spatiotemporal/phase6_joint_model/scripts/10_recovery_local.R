source("docs/experimental/spatiotemporal/phase6_joint_model/scripts/common.R")
# Confirmation panels. Development used seeds 90001-94001 only.
tasks <- rbind(expand.grid(scenario = "multiple", effect = c(.5, 1, 2), rep = seq_len(reps), stringsAsFactors = FALSE),
               data.frame(scenario = "null", effect = 1, rep = seq_len(reps)))
res <- run_tasks(nrow(tasks), function(i) {
  k <- tasks[i, ]; key <- data.frame(scenario = k$scenario, effect = k$effect, replicate = k$rep)
  s <- st5_simulate(410000 + k$rep, scenario = k$scenario, effect = k$effect)
  p <- st5_input(s$records, incidence = s$abundance > 0, env = s$env)
  z <- st6_local_data(p)
  proc <- colnames(z$phi)
  # True conditional means on six transitions. The null scenario sets both driver effects to zero.
  .st6_seeded(7 + k$rep, or <- st6_oracle_local(s, if (k$scenario == "null") 0 else k$effect, c(2, 5, 12, 15, 22, 27), 60L))
  at <- match(paste(or$site, or$initial), paste(unlist(z$rows$sites), z$rows$initial))
  O <- matrix(NA_real_, nrow(z$rows), 3); O[at, ] <- as.matrix(or[, proc])
  out <- lapply(c("temporal", "forward"), function(m) {
    ix <- st5_folds(z, m, 3L)
    v <- st6_local_validate(p, z, m)
    pm <- st6_process_model(FALSE)
    v5 <- pm$st5_validate(p, z, m, blocks = 3L, grid = c(1e-4, 1e-2, 1, 100))
    H <- list(simplex = matrix(NA_real_, nrow(O), 3), linear = matrix(NA_real_, nrow(O), 3))
    for (d in v$folds) H$simplex[ix[[d$label]]$test, ] <- st6_local_predict(st6_local_fit(d$tr, d$a, d$lambda, d$spline), d$b)$phi
    for (d in v5$folds) H$linear[ix[[d$label]]$test, ] <- st5_predict(pm$.st5_refit(d), d$te, d$b)$phi
    truth <- bind_rows(lapply(names(H), function(n) bind_rows(lapply(1:3, function(j) {
      ok <- is.finite(H[[n]][, j]) & is.finite(O[, j]); h <- H[[n]][ok, j]; o <- O[ok, j]
      data.frame(key, method = m, model = n, process = proc[j], rows = sum(ok), cor = cor(h, o), slope = unname(coef(lm(o ~ h))[2]),
                 bias = mean(h - o), mean_truth = mean(o), sd_truth = sd(o), rmse = sqrt(mean((h - o)^2)), negative = mean(h < 0))
    }))))
    i6 <- cbind(key, model = "simplex", st6_local_importance(v))
    i5 <- pm$st5_importance(v5); i5 <- i5[i5$fold == "pooled", ]
    i5 <- data.frame(key, model = "linear", method = m, i5[c("feature_type", "feature", "response", "importance", "total_improvement")], row.names = NULL)
    list(truth = truth, importance = bind_rows(list(i6, i5)), scores = data.frame(key, v$scores))
  })
  list(truth = bind_rows(lapply(out, `[[`, 1)), importance = bind_rows(lapply(out, `[[`, 2)), scores = bind_rows(lapply(out, `[[`, 3)))
})
collect(res, "recovery_local")
