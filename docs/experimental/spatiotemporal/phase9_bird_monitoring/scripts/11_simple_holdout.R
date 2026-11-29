# A basic out-of-sample check: fit on part of the surveys, score on pairs among surveys the fit never saw (q = 2, incidence).
source("docs/experimental/spatiotemporal/phase9_bird_monitoring/scripts/common.R"); library(data.table)
b <- st9_panel(); s <- st9_input(b); p <- s$p; xy <- s$coords[p$sites, , drop = FALSE]; vars <- colnames(p$env)
opt <- st6_options(coords = xy, geo = "haversine", curvature = TRUE, lag_by_type = TRUE); n <- nrow(p$x); site <- p$records$site; yr <- p$records$time
r2 <- function(o, f) 1 - sum((o - f)^2) / sum((o - mean(o))^2)
run <- function(train, test, label, fold) { d <- st6_fold_data(p, list(train = train, test = test), 2L, "incidence", vars, 2000L, 2000L, 1L, opt); if (is.null(d) || is.null(d$te)) return(NULL)
  cols <- d$a$columns; fa <- st6_fit(d$tr, d$a, .01, cols$name); fn <- st6_fit(d$tr, d$a, .01, cols$name[cols$group == "nuisance"])
  te <- d$te; i <- te$i; o <- te$z$y[i]; cc <- te$z$class[i]; mf <- st6_predict(fa, te$b)[i]; mn <- st6_predict(fn, te$b)[i]
  data.table(check = label, fold = fold, class = as.character(cc), obs = o, full = mf, nuisance = mn, train_mean = tapply(d$tr$y, d$tr$class, mean)[as.character(cc)]) }
set.seed(1); rs <- sample(rep(1:5, length.out = length(p$sites))); names(rs) <- p$sites
res <- rbindlist(c(lapply(1:5, function(k) { te <- which(rs[site] == k); run(setdiff(seq_len(n), te), te, "Held-out routes (5-fold)", k) }),
  list(run(which(yr <= 2023), which(yr >= 2024), "Held-out last 3 years", 1L))))
write9(res, "simple_holdout_pairs")
sk <- res[, .(pairs = .N, mean_dissimilarity = mean(obs), r2_distance_time = r2(obs, nuisance), r2_with_environment = r2(obs, full), rmse_with_environment = sqrt(mean((obs - full)^2)), rmse_train_mean = sqrt(mean((obs - train_mean)^2))), .(check, class)]
write9(sk, "simple_holdout"); print(sk, digits = 3)
