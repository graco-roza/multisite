# Can the loss/gain accounting detect a known direction of change? Four simulated worlds with the same sites and species:
# stationary, a homogenising world (generalists spread), a specialist-decline world and one differentiating world (niches narrow). Nothing here uses real data.
source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R"); library(data.table)
root <- "docs/experimental/spatiotemporal/simulation_homogenisation"
worlds <- c("stationary", "homogenising_gain", "specialist_decline", "differentiating"); N <- 80; S <- 250; Tn <- 20; obs_frac <- .7; reps <- 10
simulate <- function(world, seed) { set.seed(seed)
  g <- sort(runif(N)); u <- runif(S, -.1, 1.1); w <- .15; D2 <- outer(g, u, function(a, b) (a - b)^2)
  P0 <- .9 * exp(-D2 / (2 * w^2)) + .01; target <- rowSums(P0)   # every site keeps the same expected richness in all worlds
  gen <- sample(S, 50); spec <- setdiff(sample(S, 110), gen)   # 50 species that can spread, 60 that can decline
  probs <- function(f) switch(world,
    stationary = P0,
    homogenising_gain = { P <- P0; P[, gen] <- pmax(P[, gen], .7 * f); P },                         # generalists colonise every site
    specialist_decline = { P <- P0; P[, spec] <- P[, spec] * (1 - .9 * f); P },                      # specialists decline everywhere
    differentiating = { P <- exp(-D2 / (2 * (w / (1 + 1.5 * f))^2)) + .01; pmin(P * target / rowSums(P), .95) })  # niches narrow at constant richness
  rec <- CJ(site = 1:N, time = 1:Tn); rec <- rec[runif(.N) < obs_frac]; X <- matrix(0L, nrow(rec), S)
  Pt <- lapply(0:(Tn - 1) / (Tn - 1), probs)
  for (r in seq_len(nrow(rec))) X[r, ] <- rbinom(S, 1, Pt[[rec$time[r]]][rec$site[r], ])
  keep <- rowSums(X) > 0; rec <- rec[keep]; X <- X[keep, , drop = FALSE]
  p <- st5_input(data.frame(site = paste0("s", rec$site), time = rec$time), abundance = X, env = matrix(g[rec$site], ncol = 1, dimnames = list(NULL, "gradient")))
  list(p = p, rec = rec, X = X) }
# True mean spatial dissimilarity of each year, D = 1 - zeta2 / mean richness, over all site pairs in that year.
dyear <- function(rec, X) rbindlist(lapply(sort(unique(rec$time)), function(t) { i <- which(rec$time == t); if (length(i) < 3) return(NULL); A <- X[i, , drop = FALSE]; sh <- tcrossprod(A); r <- rowSums(A); d <- 1 - sh / ((outer(r, r, "+")) / 2); data.table(year = t, D = mean(d[upper.tri(d)])) }))
out <- list()
for (world in worlds) for (rep in seq_len(reps)) { sm <- simulate(world, 1000 * match(world, worlds) + rep); p <- sm$p
  dy <- dyear(sm$rec, sm$X); slope <- coef(lm(D ~ year, dy))[["year"]] * 10
  for (lg in c(1L, 10L)) { z <- st8_data(p, 2L, "change", "incidence", 1500L, lag = lg, seed = rep)
    out[[length(out) + 1]] <- data.table(world, rep, lag = lg, D_first = mean(dy$D[1:3]), D_last = mean(tail(dy$D, 3)), true_trend_per_decade = slope, net_change = mean(z$y - z$baseline), t(setNames(colMeans(z$phi), colnames(z$phi)))) } }
res <- rbindlist(out); fwrite(res, file.path(root, "results/simulation_runs.csv"))
sm <- res[, c(list(n = .N), lapply(.SD, mean)), .(world, lag), .SDcols = c("D_first", "D_last", "true_trend_per_decade", "net_change", "loss_hom", "loss_dif", "gain_hom", "gain_dif")]
sd_ <- res[, lapply(.SD, sd), .(world, lag), .SDcols = c("net_change", "loss_hom", "loss_dif", "gain_hom", "gain_dif")]
fwrite(sm, file.path(root, "results/simulation_summary.csv")); fwrite(sd_, file.path(root, "results/simulation_sd.csv")); print(sm, digits = 3); print(sd_, digits = 2)
