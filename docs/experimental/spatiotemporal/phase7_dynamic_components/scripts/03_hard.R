# The generator in which contraction of pair dissimilarity was not recovered, and a spatial generator
# with mixed-sign niches on T (replacement) and one-direction niches on R (richness).
source("docs/experimental/spatiotemporal/phase7_dynamic_components/scripts/common.R")
first <- as.integer(Sys.getenv("ST7_SEED", "520000")); label <- Sys.getenv("ST7_LABEL", "hard")
tasks <- expand.grid(rep = seq_len(reps), effect = c(0, .5, 1, 2), kind = c("phase5", "spatial"), stringsAsFactors = FALSE)
static <- function(seed, effect, n = 60L, S = 120L, times = 4L) { set.seed(seed)
  E <- matrix(rnorm(n * times * 4), n * times, dimnames = list(NULL, c("T", "R", "noise1", "noise2")))
  bt <- rnorm(S) * 1.2 * effect; br <- abs(rnorm(S, .6, .3)) * effect; al <- rnorm(S, -.6, 1)
  x <- matrix(runif(n * times * S), n * times) < plogis(outer(E[, 1], bt) + outer(E[, 2], br) + rep(al, each = n * times))
  list(records = data.frame(site = as.character(rep(seq_len(n), times)), time = rep(seq_len(times), each = n)), incidence = x, env = E) }
res <- run_tasks(nrow(tasks), function(i) {
  k <- tasks[i, ]; if (k$kind == "spatial") s <- static(first + 5000 + k$rep, k$effect) else {
    s <- st5_simulate(first + k$rep, scenario = if (k$effect == 0) "null" else "multiple", effect = k$effect); s$incidence <- s$abundance > 0 }
  p <- st5_input(s$records, incidence = s$incidence, env = s$env); site <- unique(p$records$site)
  blocks <- setNames(rep(1:4, length.out = length(site))[order(order(runif(length(site))))], site)
  one <- function(type, family, m) { z <- st7_data(p, type, 128L); v <- st7_validate(p, z, family, m, blocks)
    if (!length(v$folds)) return(NULL); data.frame(kind = k$kind, effect = k$effect, rep = k$rep, type, family, method = m, st7_importance(v), row.names = NULL) }
  if (k$kind == "spatial") one("spatial", "simplex", "spatial") else bind_rows(list(one("temporal", "simplex", "temporal"),
    one("spatiotemporal", "poisson", "temporal"), one("spatiotemporal", "ridge", "temporal")))
})
imp <- bind_rows(res); save7(imp, paste0(label, "_importance")); library(data.table); I <- as.data.table(imp)
top <- I[, .(first = feature[which.max(importance)], skill = skill[1]), .(kind, type, response, effect, rep)]
fwrite(top[, .(D1 = round(100 * mean(first %in% c("E1", "T"))), D2 = round(100 * mean(first %in% c("E2", "R"))), noise = round(100 * mean(grepl("noise", first))), skill = round(median(skill), 3)), .(kind, type, response, effect)], sep = "\t")
