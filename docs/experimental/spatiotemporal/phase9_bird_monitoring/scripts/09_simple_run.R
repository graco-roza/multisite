# A plain first run: fit once on all the data, no held-out checks, no repeats. Everything is in-sample and descriptive.
source("docs/experimental/spatiotemporal/phase9_bird_monitoring/scripts/common.R"); library(data.table)
tag <- Sys.getenv("ST9_TAG", "")
b <- st9_panel(); s <- st9_input(b); p <- s$p; xy <- s$coords[p$sites, , drop = FALSE]; vars <- colnames(p$env)
cat("surveys", nrow(p$x), "routes", length(p$sites), "years", length(p$times), "species", ncol(p$x), "\n")
# 1. Joint dissimilarity at q = 2 (incidence): 1 - zeta2 / mean richness for pairs of surveys, fitted once.
opt <- st6_options(coords = xy, geo = "haversine", curvature = TRUE, lag_by_type = TRUE); all <- seq_len(nrow(p$x))
joint <- lapply(c(2L, 4L), function(q) { d <- st6_fold_data(p, list(train = all, test = all), q, "incidence", vars, 2000L, 2000L, 1L, opt); z <- d$tr; a <- d$a; i <- st6_valid(z, a)
  cols <- function(keep) with(a$columns, name[group == "nuisance" | predictor %in% keep])
  mse <- function(keep) { f <- st6_fit(z, a, .01, cols(keep)); mu <- st6_predict(f, a); st6_loss(z, mu, i) }
  full <- mse(vars); nuis <- mse(character()); base <- st6_loss(z, rep(mean(z$y[i]), length(z$y)), i)
  r2 <- function(m, o) merge(m[, c("class", "mse")], o[, c("class", "mse")], by = "class", suffixes = c("", "_0"))
  skill <- data.table(q, class = full$class, mean_dissimilarity = tapply(z$y[i], z$class[i], mean)[full$class], r2_nuisance_only = 1 - nuis$mse / base$mse, r2_with_environment = 1 - full$mse / base$mse)
  drop <- rbindlist(lapply(vars, function(v) { m <- mse(setdiff(vars, v)); data.table(q, predictor = v, class = m$class, lost_r2_without = (m$mse - full$mse) / base$mse) }))
  list(skill = skill, drop = drop, sampled = z$class |> table() |> as.data.table() |> setNames(c("class", "sampled")) |> transform(q = q), possible = d$counts) })
write9(rbindlist(lapply(joint, `[[`, "skill")), paste0("simple_joint_fit", tag)); write9(rbindlist(lapply(joint, `[[`, "drop")), paste0("simple_joint_drop_one", tag))
# 2. Spatial turnover and nestedness (pairs of routes in the same year): means and Spearman correlation with predictor differences.
zs <- st8_data(p, 2L, "spatial", "incidence", 2000L, seed = 1); pr <- data.table(turnover = zs$phi[, 1], nestedness = zs$phi[, 2], total = zs$y)
sp <- rbindlist(lapply(vars, function(v) { x <- abs(p$env[zs$a[, 1], v] - p$env[zs$a[, 2], v]); g <- sqrt(rowSums((xy[p$records$site[zs$a[, 1]], ] - xy[p$records$site[zs$a[, 2]], ])^2)); data.table(predictor = v,
  rho_turnover = cor(x, pr$turnover, method = "spearman", use = "c"), rho_nestedness = cor(x, pr$nestedness, method = "spearman", use = "c")) }))
geo <- data.table(predictor = "geographic distance", rho_turnover = cor(sqrt(rowSums((xy[p$records$site[zs$a[, 1]], ] - xy[p$records$site[zs$a[, 2]], ])^2)), pr$turnover, method = "spearman"), rho_nestedness = cor(sqrt(rowSums((xy[p$records$site[zs$a[, 1]], ] - xy[p$records$site[zs$a[, 2]], ])^2)), pr$nestedness, method = "spearman"))
write9(rbind(sp, geo), paste0("simple_spatial_correlations", tag)); write9(data.table(turnover = mean(pr$turnover), nestedness = mean(pr$nestedness), total = mean(pr$total), pairs = nrow(pr)), paste0("simple_spatial_means", tag))
# 3. Local change at one year, and the four Tatsumi components for matched annual contrasts.
zl <- st8_data(p, 2L, "local", "incidence", Inf, lag = 1); zc <- st8_data(p, 2L, "change", "incidence", 512L, lag = 1, seed = 1)
write9(data.table(loss = mean(zl$phi[, 1]), gain = mean(zl$phi[, 2]), pairs = nrow(zl$phi)), paste0("simple_local", tag))
write9(data.table(component = colnames(zc$phi), mean = colMeans(zc$phi), net_change_in_dissimilarity = mean(zc$y - zc$baseline), contrasts = nrow(zc$phi)), paste0("simple_tatsumi", tag))
cat("done\n")
