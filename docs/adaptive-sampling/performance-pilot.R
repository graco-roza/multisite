library(multisite)
data(epa_lakes)
e <- log10(epa_lakes$environment[c("TP", "TN", "Chla")])
set.seed(119)
train <- sample.int(nrow(e), round(.7*nrow(e)))
e <- e[train, ]
x <- epa_lakes$community[train, ]
clock <- function(name, f) {
  t <- system.time(value <- f())
  cat(name, "elapsed_s", t[["elapsed"]], "\n")
  flush.console()
  value
}
for (k in c(2L, 3L, 8L)) {
  z <- clock(paste("sampler", k), function() msgdum_sampling(e, k, repeats = 1L, min_sets = 3000,
    max_sets = 300000, reference_sets = 100000, exact_pairwise = TRUE,
    transformed = k == 3L, seed = 12))
  print(summary(z)); rm(z); gc()
}
for (size in c(3000L, 30000L, 300000L)) {
  k <- 8L
  sets <- clock(paste("draw", size), function() withr::with_seed(5, multisite:::coverage_draw_cpp(
    multisite:::coverage_sampler_cpp(nrow(e), k, lchoose(nrow(e), k)), size)))
  d <- clock(paste("design", size), function() msgdum_component_design(e, sets))
  y <- clock(paste("response", size), function() msgdum_component_response(x, sets))
  model <- clock(paste("components fit", size), function() msgdum_fit_components(d, y, ridge=.001))
  if (size <= 30000) {
    invisible(clock(paste("components predictor importance", size), function()
      msgdum_component_importance(model, d, y, resolution = "predictor")))
  }
  rm(d,y,model); gc()
}
