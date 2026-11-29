source("docs/experimental/spatiotemporal/phase6_joint_model/scripts/common.R")
source(file.path(base, "phase5_model/scripts/archives.R"))
spatial_blocks <- function(site, x, y, n = 3L) { z <- ord <- order(x, y); z[ord] <- cut(seq_along(ord), n, labels = FALSE); setNames(z, site) }
lake <- st5_lake_archive(file.path(base, "phase4_swedish_lakes"))
sets <- names(lake$inputs)
tasks <- rbind(expand.grid(dataset = sets, metric = "incidence", q = 2L, seed = 1:5, stringsAsFactors = FALSE),
               expand.grid(dataset = sets, metric = c("turnover", "abundance"), q = 2L, seed = 1L, stringsAsFactors = FALSE),
               expand.grid(dataset = sets, metric = "incidence", q = c(3L, 4L, 6L), seed = 1L, stringsAsFactors = FALSE))
opt <- st6_options(curvature = TRUE, lag_by_type = TRUE)
res <- run_tasks(nrow(tasks), function(i) {
  k <- tasks[i, ]; p <- lake$inputs[[k$dataset]]$p; key <- data.frame(dataset = k$dataset, seed = k$seed, geography = FALSE)
  # Seeds, folds, budgets and combinations equal those of the original design in 06_empirical.R.
  out <- lapply(c("spatial", "temporal", "forward"), function(m) {
    v <- st6_validate(p, k$q, k$metric, m, lake$blocks, budget = 2000L, test_budget = 2000L, inner_budget = 1000L, blocks = if (m == "spatial") 3L else 4L,
                      inner_blocks = 3L, opt = opt, deviations = "spread", m0 = FALSE, natural = FALSE, seed = 100L * k$seed)
    im <- st6_importance(v)
    list(data.frame(key, v$scores), data.frame(key, im))
  })
  list(scores = bind_rows(lapply(out, `[[`, 1)), importance = bind_rows(lapply(out, `[[`, 2)))
})
collect(res, "lake_extended")
curves <- run_tasks(length(sets), function(i) {
  p <- lake$inputs[[i]]$p; s <- bind_rows(lapply(res, `[[`, "scores"))
  lam <- median(s$lambda[s$dataset == sets[i] & s$model == "M1" & s$method == "temporal" & s$q == 2 & s$metric == "incidence"]); stopifnot(is.finite(lam))
  basis <- st6_basis(p, seq_len(nrow(p$x)))
  list(curves = bind_rows(lapply(1:5, function(h) {
    cc <- st6_combinations(p, 2, 4000L, seed = 60 + h); z <- st6_data(p, cc); d <- st6_design(p, cc$idx, basis, curvature = TRUE, lag_by_type = TRUE)
    co <- st6_coefficients(st6_fit(z, d, lam)); get <- function(nm) unname(ifelse(nm %in% names(co), co[nm], 0))
    bind_rows(lapply(basis$vars, function(v) {
      x <- seq(quantile(p$env[, v], .01, na.rm = TRUE), quantile(p$env[, v], .99, na.rm = TRUE), length.out = 60); sp <- .st6_spline(basis, v, x)
      data.frame(dataset = sets[i], seed = h, lambda = lam, predictor = v, value = x, position = get(paste0(v, ":P")) * sp$z + get(paste0(v, ":Q")) * sp$z^2,
                 spread = drop(sp$B %*% sapply(paste0(v, ":S", 1:3), get)), time = get("time"), time_mixed = get("time_mixed"),
                 pi_temporal = get("pi_temporal"), pi_mixed = get("pi_mixed"))
    }))
  })))
})
collect(curves, "lake_extended")
