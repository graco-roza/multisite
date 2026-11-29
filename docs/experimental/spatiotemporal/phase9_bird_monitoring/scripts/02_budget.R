# Sampling-budget convergence for the matched dynamics (per date contrast) and the joint model, incidence, q = 2 and 6, three sampling seeds.
source("docs/experimental/spatiotemporal/phase9_bird_monitoring/scripts/common.R"); library(data.table)
b <- st9_panel(); s <- st9_input(b); p <- s$p; xy <- s$coords[p$sites, , drop = FALSE]
dyn <- c(64L, 128L, 256L, 512L); jnt <- c(224L, 448L, 896L, 1792L)
tasks <- rbind(data.frame(kind = "dynamic", budget = rep(dyn, 6), q = rep(c(2L, 6L), each = 12), seed = rep(rep(1:3, each = 4), 2)),
               data.frame(kind = "joint", budget = rep(jnt, 6), q = rep(c(2L, 6L), each = 12), seed = rep(rep(1:3, each = 4), 2)))
res <- work8(seq_len(nrow(tasks)), function(i) { k <- tasks[i, ]; message(k$kind, " ", k$budget, " q", k$q, " s", k$seed)
  if (k$kind == "dynamic") { z <- st8_data(p, k$q, "change", "incidence", k$budget, lag = 1, seed = 810L + k$seed)
    v <- st8_validate(p, z, method = "temporal", coords = xy); imp <- v$importance[v$importance$adjust & v$importance$model == "independent", ]
    data.frame(k, sampled = nrow(z$a), eligible = z$eligible, response = imp$component, feature = imp$feature, importance = imp$importance, skill = imp$skill) }
  else { j <- st9_joint(p, k$q, "incidence", "temporal", coords = xy, budget = k$budget, seed = 8L + 100L * k$seed)
    imp <- j$importance[j$importance$adjust & j$importance$class %in% c("spatial", "temporal", "mixed", "overall"), ]
    data.frame(k, sampled = k$budget, eligible = NA, response = imp$class, feature = imp$feature, importance = imp$importance, skill = imp$skill) } })
r <- rbindlist(res); write9(r, "budget_convergence_raw")
a <- r[, .(importance = mean(importance), skill = mean(skill)), .(kind, q, budget, response, feature)]
nxt <- function(x) { b <- sort(unique(x$budget)); rbindlist(lapply(seq_len(length(b) - 1), function(i) { u <- x[budget == b[i]]; w <- x[budget == b[i + 1]]; m <- merge(u, w, by = c("feature"), suffixes = c("_a", "_b"))
  data.table(budget = b[i], next_budget = b[i + 1], d_skill = abs(m$skill_a[1] - m$skill_b[1]), rho = if (nrow(m) > 2) cor(m$importance_a, m$importance_b, method = "spearman") else NA_real_) })) }
st <- a[, nxt(.SD), .(kind, q, response)]; write9(st, "budget_convergence")
ok <- st[, .(pass = all(d_skill < 0.01, na.rm = TRUE) & all(rho >= 0.9, na.rm = TRUE), worst_d = max(d_skill, na.rm = TRUE), worst_rho = min(rho, na.rm = TRUE)), .(kind, budget)]
choice <- ok[, .(budget = if (any(pass)) min(budget[pass]) else max(c(dyn, jnt)[c(dyn, jnt) >= 0] * 0 + max(ifelse(kind[1] == "dynamic", max(dyn), max(jnt))))), kind]
write9(ok, "budget_rule"); write9(choice, "budget_choice"); print(ok); print(choice)
