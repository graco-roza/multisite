# Plain run on the lake phytoplankton: one in-sample fit, a spatial turnover/nestedness summary, local loss/gain, Tatsumi components, and two basic hold-outs.
source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R"); library(data.table)
for (f in Sys.glob("docs/experimental/spatiotemporal/phase10_phytoplankton/R/*.R")) source(f)
root10 <- "docs/experimental/spatiotemporal/phase10_phytoplankton"; dir.create(file.path(root10, "results"), showWarnings = FALSE)
w10 <- function(x, n) data.table::fwrite(x, file.path(root10, "results", paste0(n, ".csv")))
b <- st10_panel(); s <- st10_input(b); p <- s$p; xy <- s$coords[p$sites, , drop = FALSE]; vars <- colnames(p$env); n <- nrow(p$x); site <- p$records$site; yr <- p$records$time
w10(data.table(lake_years_total = nrow(b$events), lake_years_used = n, lakes = length(p$sites), years = length(p$times), taxa = ncol(p$x)), "data_counts")
opt <- st6_options(coords = xy, geo = "haversine", curvature = TRUE, lag_by_type = TRUE); all <- seq_len(n)
r2 <- function(o, f) 1 - sum((o - f)^2) / sum((o - mean(o))^2)
# 1. In-sample fit, R2 within each comparison type, and drop-one.
fit_q <- function(q) { d <- st6_fold_data(p, list(train = all, test = all), q, "incidence", vars, 2000L, 2000L, 1L, opt); z <- d$tr; a <- d$a; i <- st6_valid(z, a); cc <- z$class[i]; o <- z$y[i]
  pred <- function(keep) { cols <- with(a$columns, name[group == "nuisance" | predictor %in% keep]); st6_predict(st6_fit(z, a, .01, cols), a)[i] }
  by <- function(m) sapply(levels(droplevels(cc)), function(k) r2(o[cc == k], m[cc == k])); full <- pred(vars)
  list(skill = data.table(q, class = levels(droplevels(cc)), mean_dissimilarity = as.vector(tapply(o, cc, mean)), r2_distance_time = by(pred(character())), r2_with_environment = by(full)),
       drop = rbindlist(lapply(vars, function(v) data.table(q, predictor = v, class = levels(droplevels(cc)), lost_r2_without = by(full) - by(pred(setdiff(vars, v)))))),
       pairs = data.table(q, class = as.character(cc), obs = o, full = full, nuisance = pred(character()), a = z$idx[i, 1], b = z$idx[i, 2])) }
fq <- lapply(c(2L, 4L), fit_q); w10(rbindlist(lapply(fq, `[[`, "skill")), "fit"); w10(rbindlist(lapply(fq, `[[`, "drop")), "drop_one")
pr <- fq[[1]]$pairs; for (v in vars) set(pr, j = v, value = abs(p$env[pr$a, v] - p$env[pr$b, v])); w10(pr[, !c("a", "b")], "pairs_q2")
# 2. Spatial turnover and nestedness, local loss and gain, Tatsumi components.
zs <- st8_data(p, 2L, "spatial", "incidence", 2000L, seed = 1); sp <- data.table(turnover = zs$phi[, 1], nestedness = zs$phi[, 2])
hav <- function(a, b) { r <- pi / 180; d <- sin((a[, 1] - b[, 1]) * r / 2)^2 + cos(a[, 1] * r) * cos(b[, 1] * r) * sin((a[, 2] - b[, 2]) * r / 2)^2; 12742 * asin(sqrt(d)) }
sp[, km := hav(xy[site[zs$a[, 1]], ], xy[site[zs$a[, 2]], ])]; for (v in vars) set(sp, j = v, value = abs(p$env[zs$a[, 1], v] - p$env[zs$a[, 2], v])); w10(sp, "spatial_pairs")
w10(rbindlist(lapply(c(vars, "km"), function(v) data.table(variable = v, rho_turnover = cor(sp[[v]], sp$turnover, method = "spearman"), rho_nestedness = cor(sp[[v]], sp$nestedness, method = "spearman")))), "spatial_correlations")
w10(data.table(turnover = mean(sp$turnover), nestedness = mean(sp$nestedness), pairs = nrow(sp)), "spatial_means")
loc <- tryCatch({ zl <- st8_data(p, 2L, "local", "incidence", Inf, lag = 1); data.table(loss = mean(zl$phi[, 1]), gain = mean(zl$phi[, 2]), pairs = nrow(zl$phi)) }, error = function(e) data.table(loss = NA_real_, gain = NA_real_, pairs = 0L)); w10(loc, "local")
tat <- tryCatch({ zc <- st8_data(p, 2L, "change", "incidence", 512L, lag = 1, seed = 1); data.table(component = colnames(zc$phi), mean = colMeans(zc$phi), net_change_in_dissimilarity = mean(zc$y - zc$baseline), contrasts = nrow(zc$phi)) }, error = function(e) data.table(component = NA_character_, mean = NA_real_, net_change_in_dissimilarity = NA_real_, contrasts = 0L)); w10(tat, "tatsumi")
# 3. Basic hold-outs: 5-fold by lake, and the last 3 years.
run <- function(train, test, label, fold) { d <- st6_fold_data(p, list(train = train, test = test), 2L, "incidence", vars, 2000L, 2000L, 1L, opt); if (is.null(d) || is.null(d$te)) return(NULL)
  cols <- d$a$columns; fa <- st6_fit(d$tr, d$a, .01, cols$name); fn <- st6_fit(d$tr, d$a, .01, cols$name[cols$group == "nuisance"]); te <- d$te; i <- te$i; cc <- as.character(te$z$class[i])
  data.table(check = label, fold = fold, class = cc, obs = te$z$y[i], full = st6_predict(fa, te$b)[i], nuisance = st6_predict(fn, te$b)[i], train_mean = tapply(d$tr$y, d$tr$class, mean)[cc]) }
set.seed(1); rs <- sample(rep(1:5, length.out = length(p$sites))); names(rs) <- p$sites
res <- rbindlist(c(lapply(1:5, function(k) { te <- which(rs[site] == k); run(setdiff(all, te), te, "Held-out lakes (5-fold)", k) }), list(run(which(yr <= 2022), which(yr >= 2023), "Held-out last 3 years", 1L))))
hk <- res[, .(pairs = .N, r2_distance_time = r2(obs, nuisance), r2_with_environment = r2(obs, full), rmse_with_environment = sqrt(mean((obs - full)^2)), rmse_train_mean = sqrt(mean((obs - train_mean)^2))), .(check, class)]
w10(hk, "holdout"); w10(res, "holdout_pairs"); print(rbindlist(lapply(fq, `[[`, "skill"))); print(hk); print(rbindlist(lapply(fq, `[[`, "drop"))[q == 2]); print(loc); print(tat)
