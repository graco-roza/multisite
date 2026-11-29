# A. Environmental position versus spread, and initial state versus change, for the fish run. Reuses the Phase IX grouping overlay
# (relabels columns of the unchanged Phase VIII design; it changes only which columns are removed together in the Shapley analysis).
source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R")
for (f in c("scheme", "joint_groups")) source(file.path("docs/experimental/spatiotemporal/phase9_bird_monitoring/R", paste0(f, ".R")))
for (f in c("fish_input", "bench")) source(file.path("docs/experimental/spatiotemporal/phase11_empirical_benchmarks/R", paste0(f, ".R")))
out <- "docs/experimental/spatiotemporal/phase11_empirical_benchmarks/results/"
a <- st11_fish_input(k = 1L, seed = 1L); p <- a$p; xy <- a$coords; rn <- .st6_seeded(9031, setNames(sample(rep(1:3, length.out = length(p$sites))), p$sites))
imp <- list(); sc <- list()
for (q in c(2L, 3L, 4L)) for (metric in c("incidence", "relative")) {
  z <- st8_data(p, q, "change", metric, if (q == 2L) Inf else 400L, lag = 1, seed = 11L)
  for (m in c("temporal", "spatial")) {
    v <- tryCatch(st9_validate(p, z, "type", method = m, site_blocks = rn, coords = xy), error = function(e) { message(conditionMessage(e)); NULL })
    if (!is.null(v)) { imp[[length(imp) + 1]] <- cbind(q = q, metric = metric, validation = m, task = "dynamic", v$importance); sc[[length(sc) + 1]] <- cbind(q = q, metric = metric, validation = m, task = "dynamic", v$scores) }
    s <- st8_data(p, q, "spatial", metric, 400L, seed = 11L)
    v <- tryCatch(st9_validate(p, s, "type", method = m, site_blocks = rn, coords = xy), error = function(e) NULL)
    if (!is.null(v)) imp[[length(imp) + 1]] <- cbind(q = q, metric = metric, validation = m, task = "static", v$importance)
    if (metric == "incidence") { j <- tryCatch(st9_joint(p, q, "incidence", m, rn, xy, scheme = "type", budget = 400L), error = function(e) NULL)
      if (!is.null(j) && nrow(j$importance)) imp[[length(imp) + 1]] <- cbind(q = q, metric = metric, validation = m, task = "joint", j$importance) } } }
data.table::fwrite(st11_bind(imp), paste0(out, "A_position_spread_importance.csv"))
