# B. Regression of the four dynamic components on REGIONAL change predictors (HadUK-Grid temperature and precipitation change, land-cover change),
# reusing the Phase VIII quasi-Poisson ridge components, reconciliation and held-out Shapley code (st8_validate). Predictors are regional and stay regional:
# every combination of hectads inside a region carries that region's value; no hectad-level environment is created, and no position/spread is built.
# The Phase VIII fold constructor is replaced (as Phase IX does for the design) by region-block folds that drop any training region sharing a hectad with a test region.
source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R")
source("docs/experimental/spatiotemporal/phase11_empirical_benchmarks/R/bird_input.R"); source("docs/experimental/spatiotemporal/phase11_empirical_benchmarks/R/bench.R")
out <- "docs/experimental/spatiotemporal/phase11_empirical_benchmarks/results/"
b <- st11_birds_load(); reg <- st11_regions(b$xy); N <- length(b$grid); pub <- b$pub[match(b$grid, b$pub$grid), ]
PER <- as.integer(Sys.getenv("ST11_PER_REGION", "6")); K <- 5L
pred <- cbind(temperature = pub$mean_cha_tavg, precipitation = pub$mean_cha_prec, land_diversity = pub$ShaneveCha,
              woodland = pub$WpercTot, arable = pub$ApercTot, grassland = pub$GpercTot, urban = pub$UpercTot, freshwater = pub$FpercTot)
stat <- cbind(elevation = pub$mean_elev, elevation_sd = pub$sd_elev)
ok <- complete.cases(pred, stat); cat("regions with complete regional predictors:", sum(ok), "of", length(ok), "\n")
make <- function(q) {
  cb <- st11_birds_combos(reg, q, PER, seed = 5L); x <- (rbind(b$pa1, b$pa2) > 0) * 1; z <- st8_account(x, cb$sets, cb$sets + N, "incidence")
  keep <- complete.cases(z$four) & ok[cb$region]; r <- cb$region[keep]
  P <- pred[r, , drop = FALSE]; S <- stat[r, , drop = FALSE]
  list(region = r, phi = z$four[keep, , drop = FALSE], D0 = z$endpoint[keep, "D0"], D1 = z$endpoint[keep, "D1"], alpha0 = z$endpoint[keep, "alpha0"], P = P, S = S,
       xy = as.matrix(b$xy[r, ]))
}
scheme_groups <- list(full = list(temperature = "temperature", precipitation = "precipitation", land_diversity = "land_diversity", woodland = "woodland", arable = "arable", urban = "urban"),
                      theme = list(climate = c("temperature", "precipitation"), land_cover = c("land_diversity", "woodland", "arable", "grassland", "urban", "freshwater")))
fold_obj <- function(d, tr, te) {
  cols <- data.frame(name = c("initial_dissimilarity", "initial_mean_richness", colnames(d$S), "x", "y", colnames(d$P)),
    predictor = c("", "", rep("", ncol(d$S)), "", "", colnames(d$P)), group = c("nuisance", "nuisance", rep("nuisance", ncol(d$S)), "geography", "geography", rep("environment", ncol(d$P))))
  X <- cbind(d$D0, log1p(d$alpha0), d$S, d$xy / 1e5, d$P); colnames(X) <- cols$name
  sub <- function(i) list(phi = d$phi[i, , drop = FALSE], y = d$D1[i], baseline = d$D0[i], weight_group = d$region[i], type = "change")
  mk <- function(u) list(x = X[u, , drop = FALSE], columns = cols, extrapolation = rep(0, length(u)), missing = rep(FALSE, length(u)))
  list(tr = sub(tr), te = sub(te), a = mk(tr), b = mk(te), i = seq_along(tr), j = seq_along(te), training = tr, testing = te, family = "dynamic")
}
blocks_of <- function(rs, k) { km <- kmeans(scale(as.matrix(b$xy[rs, ])), centers = k, nstart = 5); setNames(km$cluster, rs) }
make_folds <- function(d) {
  set.seed(21); regs <- sort(unique(d$region)); blk <- blocks_of(regs, K); res <- list()
  split_fold <- function(rs, blk, lab, rows_of) {
    te_r <- rs[blk[as.character(rs)] == lab]; hec <- unique(unlist(reg[te_r])); tr_r <- rs[!vapply(rs, function(r) any(reg[[r]] %in% hec), NA)]
    list(train = which(d$region %in% tr_r & rows_of), test = which(d$region %in% te_r & rows_of), n_dropped_regions = length(rs) - length(tr_r) - length(te_r)) }
  all_rows <- rep(TRUE, length(d$region))
  for (k in seq_len(K)) { f <- split_fold(regs, blk, k, all_rows); if (length(f$train) < 200 || length(f$test) < 50) next
    o <- fold_obj(d, f$train, f$test); o$label <- paste0("region_block_", k); o$dropped_regions <- f$n_dropped_regions
    trr <- sort(unique(d$region[f$train])); ib <- blocks_of(trr, 3); inner <- list(); inrows <- seq_along(d$region) %in% f$train
    for (m in 1:3) { g <- split_fold(trr, ib, m, inrows); if (length(g$train) >= 100 && length(g$test) >= 30) inner[[length(inner) + 1]] <- fold_obj(d, g$train, g$test) }
    o$inner <- inner; res[[length(res) + 1]] <- o }
  res }
orig <- get("st8_folds", globalenv()); sc <- imp <- list()
for (q in c(2L, 4L, 6L)) { d <- make(q); cat("q", q, "rows", length(d$region), "regions", length(unique(d$region)), "\n"); fl <- make_folds(d)
  assign("st8_folds", function(...) fl, globalenv())
  for (sch in names(scheme_groups)) {
    cat(" scheme", sch, "\n"); z <- list(type = "change"); v <- tryCatch(st8_validate(list(env = pred), z, family = "dynamic", method = "temporal", groups = scheme_groups[[sch]]), error = function(e) { message("failed: ", conditionMessage(e)); NULL })
    if (!is.null(v)) { sc[[length(sc) + 1]] <- cbind(q = q, scheme = sch, v$scores); imp[[length(imp) + 1]] <- cbind(q = q, scheme = sch, v$importance) } }
  assign("st8_folds", orig, globalenv()) }
data.table::fwrite(st11_bind(sc), paste0(out, "B_regression_scores.csv")); data.table::fwrite(st11_bind(imp), paste0(out, "B_regression_importance.csv"))
