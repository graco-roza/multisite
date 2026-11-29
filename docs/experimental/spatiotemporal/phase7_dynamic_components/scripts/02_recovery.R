source("docs/experimental/spatiotemporal/phase7_dynamic_components/scripts/common.R")
first <- as.integer(Sys.getenv("ST7_SEED", "510000")); label <- Sys.getenv("ST7_LABEL", "recovery")
tasks <- expand.grid(rep = seq_len(reps), effect = c(0, .5, 1, 2))
res <- run_tasks(nrow(tasks), function(i) {
  k <- tasks[i, ]; s <- st7_simulate(first + k$rep, k$effect); p <- st5_input(s$records, incidence = s$incidence, env = s$env)
  site <- unique(p$records$site); blocks <- setNames(rep(1:4, length.out = length(site))[order(order(runif(length(site))))], site)
  one <- function(type, family) { z <- st7_data(p, type, 128L); tr <- st7_truth(s, p, z)
    lapply(c("temporal", "spatial"), function(m) { v <- st7_validate(p, z, family, m, blocks); if (!length(v$folds)) return(NULL)
      key <- data.frame(effect = k$effect, rep = k$rep, type, family, method = m)
      mu <- do.call(rbind, lapply(v$folds, function(d) d$mu[d$j, , drop = FALSE])); te <- unlist(lapply(v$folds, function(d) d$test[d$j]))
      ref <- tr[te, colnames(mu), drop = FALSE]
      cap <- data.frame(key, response = colnames(mu), cor = sapply(colnames(mu), function(c) suppressWarnings(cor(mu[, c], ref[, c]))),
        slope = sapply(colnames(mu), function(c) unname(coef(lm(ref[, c] ~ mu[, c]))[2])), bias = colMeans(mu - ref), mean = colMeans(ref), row.names = NULL)
      list(cap = cap, imp = data.frame(key, st7_importance(v), row.names = NULL)) }) }
  o <- Filter(Negate(is.null), c(one("temporal", "simplex"), one("spatiotemporal", "poisson"), one("spatiotemporal", "ridge")))
  list(capture = bind_rows(lapply(o, `[[`, "cap")), importance = bind_rows(lapply(o, `[[`, "imp")))
})
cap <- bind_rows(lapply(res, `[[`, "capture")); imp <- bind_rows(lapply(res, `[[`, "importance"))
save7(cap, paste0(label, "_capture")); save7(imp, paste0(label, "_importance"))
library(data.table); C <- as.data.table(cap); I <- as.data.table(imp)
print(C[, .(cor = median(cor, na.rm = TRUE), slope = median(slope, na.rm = TRUE), bias = mean(bias) / mean(abs(mean))), .(type, family, response, method, effect)][order(type, family, method, response, effect)], nrows = 300)
top <- I[, .(first = feature[which.max(importance)], skill = skill[1]), .(type, family, response, method, effect, rep)]
print(top[, .(E1 = round(100 * mean(first == "E1")), E2 = round(100 * mean(first == "E2")), noise = round(100 * mean(grepl("noise", first))), skill = round(median(skill), 3)), .(type, family, method, response, effect)][order(type, family, method, response, effect)], nrows = 300)
