# Land-cover radius sensitivity (see PREDECLARED_RADII.md): the main design at 1, 3, 10 and 25 km, one sampling seed, temporal and held-route validation.
source("docs/experimental/spatiotemporal/phase9_bird_monitoring/scripts/common.R"); library(data.table)
smoke <- nzchar(Sys.getenv("ST9_SMOKE")); ch <- read9("budget_choice"); Bd <- ch$budget[ch$kind == "dynamic"]; Bj <- ch$budget[ch$kind == "joint"]; if (smoke) { Bd <- 64L; Bj <- 224L }
radii <- c(1000, 3000, 10000, 25000); D <- lapply(radii, function(r) { b <- st9_panel(radius = r); s <- st9_input(b); p <- s$p; xy <- s$coords[p$sites, , drop = FALSE]
  rn <- .st6_seeded(9031, setNames(sample(rep(1:3, length.out = length(p$sites))), p$sites)); list(p = p, xy = xy, rn = rn) }); names(D) <- radii
valid <- function(d, m) switch(m, temporal = list(method = "temporal", site_blocks = NULL), held_site = list(method = "spatial", site_blocks = d$rn))
grid <- rbind(expand.grid(task = c("dynamic", "static", "joint"), q = c(2L, 3L, 4L, 6L), metric = c("incidence", "relative"), stringsAsFactors = FALSE), data.frame(task = "local", q = 2L, metric = "incidence"))
tasks <- merge(expand.grid(radius = radii, i = seq_len(nrow(grid))), data.frame(i = seq_len(nrow(grid)), grid)); tasks <- merge(tasks, data.frame(validation = c("temporal", "held_site"))); tasks$metric <- ifelse(tasks$task == "joint" & tasks$metric == "relative", "abundance", tasks$metric)
if (smoke) tasks <- tasks[c(1, 40, 90, 150), ]; cat("tasks", nrow(tasks), "\n")
res <- parallel::mclapply(seq_len(nrow(tasks)), function(i) tryCatch({ k <- tasks[i, ]; d <- D[[as.character(k$radius)]]; p <- d$p; xy <- d$xy; V <- valid(d, k$validation); options(st9.vars = colnames(p$env)); set.seed(1)
  key <- data.frame(radius = k$radius, task = k$task, q = k$q, metric = k$metric, validation = k$validation)
  st <- function(v, extra) lapply(v[c("scores", "importance")], function(x) if (is.data.frame(x) && nrow(x)) cbind(key, extra, x))
  if (k$task == "dynamic") { z <- st8_data(p, k$q, "change", k$metric, Bd, lag = 1, seed = 811); st(st8_validate(p, z, method = V$method, site_blocks = V$site_blocks, coords = xy), data.frame(sampled = nrow(z$a))) }
  else if (k$task == "static") { z <- st8_data(p, k$q, "spatial", k$metric, Bd, seed = 811); st(st8_validate(p, z, method = V$method, site_blocks = V$site_blocks, coords = xy), data.frame(sampled = nrow(z$a))) }
  else if (k$task == "local") { z <- st8_data(p, 2L, "local", k$metric, Inf, lag = 1); st(st8_validate(p, z, method = V$method, site_blocks = V$site_blocks, coords = xy), data.frame(sampled = nrow(z$a))) }
  else { j <- st9_joint(p, k$q, k$metric, V$method, V$site_blocks, xy, scheme = "predictor", budget = Bj, seed = 108L); st(setNames(list(j$scores, j$importance), c("scores", "importance")), data.frame(sampled = Bj)) }
}, error = function(e) list(error = data.frame(id = i, message = conditionMessage(e)))), mc.cores = as.integer(Sys.getenv("ST9_WORKERS", "6")), mc.preschedule = FALSE)
err <- rbindlist(lapply(res, function(x) x$error), fill = TRUE); if (nrow(err)) { print(err); write9(cbind(tasks[err$id, ], err), "radii_errors") }
for (n in c("scores", "importance")) write9(rbindlist(lapply(res, function(x) x[[n]]), fill = TRUE), paste0("radii_", n), raw = TRUE); cat("done\n")
