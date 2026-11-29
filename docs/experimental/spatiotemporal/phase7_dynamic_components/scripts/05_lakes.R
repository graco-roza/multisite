source("docs/experimental/spatiotemporal/phase7_dynamic_components/scripts/common.R")
source(file.path(base, "phase5_model/scripts/archives.R"))
spatial_blocks <- function(site, x, y, n = 3L) { z <- ord <- order(x, y); z[ord] <- cut(seq_along(ord), n, labels = FALSE); setNames(z, site) }
lake <- st5_lake_archive(file.path(base, "phase4_swedish_lakes")); set.seed(77)
# Random site blocks keep every fold inside the sampled environmental range.
blocks <- lapply(lake$inputs, function(x) { s <- unique(x$p$records$site); setNames(sample(rep(1:4, length.out = length(s))), s) })
tasks <- expand.grid(dataset = names(lake$inputs), part = c("spatial", "temporal", "four", "cross"), method = c("spatial", "temporal"), stringsAsFactors = FALSE)
res <- run_tasks(nrow(tasks), function(i) { k <- tasks[i, ]; a <- lake$inputs[[k$dataset]]$p; p <- st5_input(a$records, incidence = a$x, env = a$env)
  type <- if (k$part %in% c("four", "cross")) "spatiotemporal" else k$part; fam <- c(spatial = "simplex", temporal = "simplex", four = "poisson", cross = "ridge")[[k$part]]
  z <- st7_data(p, type, 128L, lag = 1); key <- data.frame(k); y <- .st7_target(z, fam); ok <- complete.cases(y)
  v <- st7_validate(p, z, fam, k$method, blocks[[k$dataset]])
  list(summary = data.frame(key, response = colnames(y), rows = nrow(y), defined = sum(ok), mean = colMeans(y[ok, , drop = FALSE]), sd = apply(y[ok, , drop = FALSE], 2, sd), row.names = NULL),
       importance = if (length(v$folds)) data.frame(key, folds = length(v$folds), st7_importance(v), row.names = NULL),
       nuisance = NULL) })
for (n in c("summary", "importance")) save7(bind_rows(lapply(res, `[[`, n)), paste0("lake_", n))
# Joint dissimilarity model inside the sampled range: original against extended design.
t2 <- expand.grid(dataset = names(lake$inputs), metric = c("incidence", "turnover", "abundance"), seed = 1:3, design = c("original", "extended"), stringsAsFactors = FALSE)
jn <- run_tasks(nrow(t2), function(i) { k <- t2[i, ]; p <- lake$inputs[[k$dataset]]$p; set.seed(900 + k$seed)
  s <- unique(p$records$site); b <- setNames(sample(rep(1:4, length.out = length(s))), s)
  opt <- if (k$design == "extended") st6_options(curvature = TRUE, lag_by_type = TRUE) else st6_options()
  bind_rows(lapply(c("spatial", "temporal"), function(m) data.frame(k, st6_validate(p, 2L, k$metric, m, b, budget = 2000L, test_budget = 2000L, inner_budget = 1000L,
    blocks = 4L, inner_blocks = 3L, opt = opt, m0 = FALSE, natural = FALSE, seed = 100L * k$seed)$scores, row.names = NULL))) })
save7(bind_rows(jn), "lake_joint")
