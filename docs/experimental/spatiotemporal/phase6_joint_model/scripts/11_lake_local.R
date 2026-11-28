source("docs/experimental/spatiotemporal/phase6_joint_model/scripts/common.R")
source(file.path(base, "phase5_model/scripts/archives.R"))
spatial_blocks <- function(site, x, y, n = 3L) { z <- ord <- order(x, y); z[ord] <- cut(seq_along(ord), n, labels = FALSE); setNames(z, site) }
lake <- st5_lake_archive(file.path(base, "phase4_swedish_lakes"))
tasks <- expand.grid(dataset = names(lake$inputs), method = c("spatial", "temporal", "forward"), stringsAsFactors = FALSE)
res <- run_tasks(nrow(tasks), function(i) {
  k <- tasks[i, ]; a <- lake$inputs[[k$dataset]]$p
  p <- st5_input(a$records, incidence = a$x, env = a$env)
  z <- st6_local_data(p, lag = 1, draws = 8L)
  v <- st6_local_validate(p, z, k$method, lake$blocks, blocks = 4L)
  key <- data.frame(dataset = k$dataset)
  co <- bind_rows(lapply(v$folds, function(d) data.frame(key, method = k$method, fold = d$label, lambda = d$lambda, spline = d$spline, rows = length(d$j))))
  list(scores = data.frame(key, v$scores), importance = data.frame(key, st6_local_importance(v)), tuning = co,
       shares = data.frame(key, method = k$method, process = colnames(z$phi), mean = colMeans(z$phi, na.rm = TRUE), attributed = mean(complete.cases(z$phi)),
                           min = apply(z$phi, 2, min, na.rm = TRUE)))
})
collect(res, "lake_local")
