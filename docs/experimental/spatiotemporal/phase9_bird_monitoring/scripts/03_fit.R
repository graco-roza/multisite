# Main fits: matched dynamics, spatial turnover/nestedness, local gain/loss and the joint model, for q = 2, 3, 4, 6 and two metrics.
source("docs/experimental/spatiotemporal/phase9_bird_monitoring/scripts/common.R"); library(data.table)
smoke <- nzchar(Sys.getenv("ST9_SMOKE")); tag <- Sys.getenv("ST9_TAG", "")
b <- st9_panel(); s <- st9_input(b); p <- s$p; xy <- s$coords[p$sites, , drop = FALSE]; stopifnot(all(is.finite(xy)))
ch <- read9("budget_choice"); Bd <- ch$budget[ch$kind == "dynamic"]; Bj <- ch$budget[ch$kind == "joint"]; if (smoke) { Bd <- 64L; Bj <- 224L }
rn <- .st6_seeded(9031, setNames(sample(rep(1:3, length.out = length(p$sites))), p$sites))
lat <- order(xy[, 1], xy[, 2]); gb <- integer(nrow(xy)); gb[lat] <- cut(seq_along(lat), 3, labels = FALSE); gb <- setNames(gb, p$sites)
valid <- function(m) switch(m, temporal = list(method = "temporal", site_blocks = NULL), held_site = list(method = "spatial", site_blocks = rn), geographic = list(method = "spatial", site_blocks = gb))
design <- function(task, qs = c(2L, 3L, 4L, 6L)) {
  g <- rbind(expand.grid(validation = c("temporal", "held_site"), scheme = c("predictor", "type", "theme"), seed = 1:3, stringsAsFactors = FALSE), data.frame(validation = "geographic", scheme = "predictor", seed = 1L))
  g <- g[g$seed == 1L | g$scheme == "predictor" & g$validation != "geographic", ]
  g <- unique(g[order(g$validation, g$scheme, g$seed), ]); merge(expand.grid(task = task, q = qs, metric = c("incidence", "relative"), stringsAsFactors = FALSE), g)
}
dyn <- design("dynamic"); dyn$lag <- 1; long <- merge(expand.grid(task = "dynamic", q = c(2L, 3L, 4L, 6L), metric = c("incidence", "relative"), lag = c(5, 10), stringsAsFactors = FALSE), data.frame(validation = "temporal", scheme = "predictor", seed = 1L))
reorg <- data.frame(task = "dynamic", q = 2L, metric = "incidence", validation = "temporal", scheme = "predictor", seed = 1L, lag = 1, stringsAsFactors = FALSE)
stat <- design("static"); stat$lag <- NA_real_
loc <- rbind(data.frame(task = "local", q = 2L, metric = "incidence", validation = rep(c("temporal", "held_site"), each = 3), scheme = "predictor", seed = 1L, lag = rep(c(1, 5, 10), 2), stringsAsFactors = FALSE))
jt <- design("joint"); jt$metric <- ifelse(jt$metric == "relative", "abundance", jt$metric); jt$lag <- NA_real_
tasks <- rbind(dyn, long, reorg, stat, loc, jt); tasks$reorganisation <- seq_len(nrow(tasks)) %in% (nrow(dyn) + nrow(long) + 1L)
if (smoke) tasks <- tasks[c(1, nrow(dyn) + 1, nrow(dyn) + nrow(long) + 2, nrow(dyn) + nrow(long) + 1 + nrow(stat) + 1, nrow(tasks) - nrow(jt) + 1), ]
cat("tasks", nrow(tasks), table(tasks$task), "\n")
store <- function(v, key) lapply(v[c("scores", "importance", "configuration")], function(d) if (is.data.frame(d) && nrow(d)) cbind(key, d))
res <- work9 <- parallel::mclapply(seq_len(nrow(tasks)), function(i) tryCatch({ k <- tasks[i, ]; set.seed(k$seed)
  V <- valid(k$validation); key <- k[, c("task", "q", "metric", "validation", "scheme", "seed", "lag", "reorganisation")]; key$id <- i
  if (k$task == "dynamic") { z <- st8_data(p, k$q, "change", k$metric, Bd, lag = k$lag, seed = 810L + k$seed)
    store(st9_validate(p, z, k$scheme, method = V$method, site_blocks = V$site_blocks, coords = xy, reorganisation = k$reorganisation), cbind(key, sampled = nrow(z$a), eligible = z$eligible)) }
  else if (k$task == "static") { z <- st8_data(p, k$q, "spatial", k$metric, Bd, seed = 810L + k$seed)
    store(st9_validate(p, z, k$scheme, method = V$method, site_blocks = V$site_blocks, coords = xy), cbind(key, sampled = nrow(z$a), eligible = z$eligible)) }
  else if (k$task == "local") { z <- st8_data(p, 2L, "local", k$metric, Inf, lag = k$lag)
    store(st9_validate(p, z, k$scheme, method = V$method, site_blocks = V$site_blocks, coords = xy), cbind(key, sampled = nrow(z$a), eligible = z$eligible)) }
  else { j <- st9_joint(p, k$q, k$metric, V$method, V$site_blocks, xy, scheme = k$scheme, budget = Bj, seed = 8L + 100L * k$seed, weightings = if (k$q == 2L && k$validation == "temporal" && k$seed == 1L && k$scheme == "predictor") c("balanced", "natural") else "balanced")
    names(j) <- sub("^", "joint_", names(j)); store(setNames(list(j$joint_scores, j$joint_importance, NULL), c("scores", "importance", "configuration")), cbind(key, sampled = Bj, eligible = NA)) }
}, error = function(e) list(error = data.frame(id = i, message = conditionMessage(e)))), mc.cores = as.integer(Sys.getenv("ST9_WORKERS", "6")), mc.preschedule = FALSE)
err <- rbindlist(lapply(res, function(x) x$error), fill = TRUE); if (nrow(err)) { print(err); write9(cbind(tasks[err$id, ], err), paste0("fit_errors", tag)) }
for (n in c("scores", "importance", "configuration")) write9(rbindlist(lapply(res, function(x) x[[n]]), fill = TRUE), paste0("fit_", n, tag), raw = TRUE)
write9(tasks, paste0("fit_tasks", tag), raw = TRUE); cat("done\n")
