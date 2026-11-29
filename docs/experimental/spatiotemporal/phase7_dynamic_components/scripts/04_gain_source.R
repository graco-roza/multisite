# In the Phase V generator, which mechanism makes local gains and losses vary? Variance of the conditional
# mean local component over redraws, by species group (1 gain from E1, 2 loss from E2, 3 swaps from E2).
source("docs/experimental/spatiotemporal/phase7_dynamic_components/scripts/common.R")
res <- run_tasks(12L * 3L, function(i) { eff <- c(.5, 1, 2)[(i - 1) %% 3 + 1]; rep <- (i - 1) %/% 3 + 1
  s <- st5_simulate(505000 + rep, scenario = "multiple", effect = eff); X <- s$abundance > 0; n <- nrow(s$xy); g <- rep(1:5, length.out = ncol(X))
  bind_rows(lapply(list(E1_gain = 1, E2_loss = 2, E2_swap = 3), function(act) { mu <- do.call(rbind, lapply(seq(3, 27, 4), function(t) { a <- (t - 1) * n + 1:n
      A <- X[a, ]; Reduce(`+`, lapply(1:40, function(h) { B <- st6_oracle_step(A, s$env[a, ], s$env[a + n, ], eff, g, act); st7_local(A, B) })) / 40 }))
    data.frame(effect = eff, rep, sd_gain = sd(mu[, "gain"]), sd_loss = sd(mu[, "loss"])) }) |> Map(f = function(d, nm) cbind(mechanism = nm, d), nm = c("E1_gain", "E2_loss", "E2_swap"))) })
r <- bind_rows(res); save7(r, "gain_source"); print(aggregate(cbind(sd_gain, sd_loss) ~ mechanism + effect, r, mean))
