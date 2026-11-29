# A. Reproduce the Magurran et al. (2015) analysis with its own metric: nine 30' latitude bands, rarefied equal haul effort,
# Jaccard (presence) and Bray-Curtis (CPUE) similarity between bands, OLS trend of the mean pairwise similarity, median distance-decay slope,
# turnover share of Jaccard dissimilarity, and temperature (Fig. 4). Primary run = K=2 hauls per band-year, all taxa, 35 rectangles.
suppressMessages({library(vegan); library(quantreg); library(betapart)})
raw <- Sys.getenv("ST11_DIR"); pan <- readRDS(file.path(raw, "A_panel_hauls.rds")); sst <- readRDS(file.path(raw, "A_sst.rds"))
H <- pan$hauls; X <- pan$cpue; out_dir <- "phase11_empirical_benchmarks/results"
ols <- function(y, x) { m <- summary(lm(y ~ x)); c(slope = coef(m)[2, 1], r2 = m$r.squared, p = coef(m)[2, 4], n = length(y)) }
repro <- function(K = 2L, R = 100L, taxa_min_years = 0L, rect_min_years = 0L, seed = 11L, full = FALSE) {
  set.seed(seed); h <- H; x <- X
  if (rect_min_years > 0) { ny <- tapply(h$Year, h$StatRec, function(y) length(unique(y))); h <- h[h$StatRec %in% names(ny)[ny >= rect_min_years], ] }
  x <- x[x$haul %in% h$haul, ]
  if (taxa_min_years > 0) { m <- merge(x, h[, c("haul", "Year")]); ty <- tapply(m$Year, m$aphia, function(y) length(unique(y))); x <- x[x$aphia %in% names(ty)[ty >= taxa_min_years], ] }
  sp <- sort(unique(x$aphia)); yrs <- sort(unique(h$Year)); M <- matrix(0, nrow(h), length(sp)); M[cbind(match(x$haul, h$haul), match(x$aphia, sp))] <- x$cpue; rownames(M) <- h$haul
  cen <- aggregate(cbind(rect_lat, rect_lon) ~ band_lat, h, mean); rad <- pi / 180
  dk <- function(i, j) { a <- cen$rect_lat[i] * rad; b <- cen$rect_lat[j] * rad; 12742 * asin(sqrt(sin((a - b) / 2)^2 + cos(a) * cos(b) * sin((cen$rect_lon[i] - cen$rect_lon[j]) * rad / 2)^2)) }
  D <- outer(seq_len(nrow(cen)), seq_len(nrow(cen)), Vectorize(dk)); dimnames(D) <- list(cen$band_lat, cen$band_lat)
  pr <- list(); ri <- list()
  for (y in yrs) { hy <- h[h$Year == y, ]; ok <- names(which(table(hy$band_lat) >= K)); if (length(ok) < 3) next
    for (r in seq_len(R)) {
      comm <- t(sapply(ok, function(b) colSums(M[sample(hy$haul[hy$band_lat == b], K), , drop = FALSE]) / K)); rownames(comm) <- ok; pa <- (comm > 0) * 1
      Jd <- as.matrix(vegdist(pa, "jaccard", binary = TRUE)); Bd <- as.matrix(vegdist(comm, "bray")); Td <- as.matrix(beta.pair(pa, "jaccard")$beta.jtu)
      ij <- which(upper.tri(Jd), arr.ind = TRUE)
      pr[[length(pr) + 1]] <- data.frame(year = y, a = ok[ij[, 1]], b = ok[ij[, 2]], jd = Jd[ij], bd = Bd[ij], jtu = Td[ij])
      ri[[length(ri) + 1]] <- data.frame(year = y, band = ok, richness = rowSums(pa)) } }
  pr <- do.call(rbind, pr); ri <- do.call(rbind, ri)
  pr <- aggregate(cbind(jd, bd, jtu) ~ year + a + b, pr, mean); pr$km <- D[cbind(pr$a, pr$b)]
  yr <- aggregate(cbind(jd, bd, jtu) ~ year, pr, mean); yr$jacc_sim <- 1 - yr$jd; yr$bray_sim <- 1 - yr$bd; yr$turnover_share <- yr$jtu / yr$jd
  rb <- aggregate(richness ~ year + band, ri, mean)
  dd <- do.call(rbind, lapply(unique(pr$year), function(y) { z <- pr[pr$year == y, ]; data.frame(year = y, slope_jacc = coef(rq((1 - jd) ~ km, tau = .5, data = z))[2]) }))
  list(yr = yr, rb = rb, dd = dd, pr = pr, taxa = length(sp), rects = length(unique(h$StatRec)))
}
res <- repro(2L, 200L); yr <- res$yr; rb <- res$rb; dd <- res$dd
J <- ols(yr$jacc_sim, yr$year); Bc <- ols(yr$bray_sim, yr$year); Rr <- ols(rb$richness, rb$year); rho <- cor.test(dd$slope_jacc, dd$year, method = "spearman")
# temperature (Fig. 4): HadISST substitute, band means of rectangle values
bt <- merge(unique(H[, c("StatRec", "band_lat")]), sst, by = "StatRec"); bt <- aggregate(sst_q1 ~ band_lat + year, bt, mean)
mt <- aggregate(sst_q1 ~ year, bt, mean); Tt <- ols(mt$sst_q1, mt$year)
pd <- do.call(rbind, lapply(split(bt, bt$year), function(z) { k <- combn(nrow(z), 2); data.frame(year = z$year[1], dT = mean(abs(z$sst_q1[k[1, ]] - z$sst_q1[k[2, ]]))) }))
cm <- merge(pd, yr[, c("year", "jd")]); sp1 <- cor.test(cm$dT, cm$jd, method = "spearman")
cen <- unique(H[, c("band_lat", "rect_lat")]); cen <- aggregate(rect_lat ~ band_lat, cen, mean); gl <- do.call(rbind, lapply(split(bt, bt$year), function(z) data.frame(year = z$year[1], slope = coef(rq(sst_q1 ~ band_lat, tau = .5, data = z))[2])))
sp2 <- cor.test(gl$slope, gl$year, method = "spearman")
tab <- rbind(
  data.frame(quantity = "total taxa in the 35 rectangles", published = "131", reproduced = as.character(res$taxa)),
  data.frame(quantity = "mean local richness (rarefied, per band-year)", published = "21.5", reproduced = sprintf("%.1f", mean(rb$richness))),
  data.frame(quantity = "richness trend (OLS r2 / p / n)", published = "0.005 / 0.15 / 252", reproduced = sprintf("%.3f / %.3g / %d", Rr["r2"], Rr["p"], Rr["n"])),
  data.frame(quantity = "mean pairwise Jaccard similarity vs year (OLS r2 / p)", published = "increase; 0.42 / <0.001", reproduced = sprintf("slope %+.4f per yr; %.2f / %.2g", J["slope"], J["r2"], J["p"])),
  data.frame(quantity = "mean pairwise Bray-Curtis similarity vs year", published = "similar pattern", reproduced = sprintf("slope %+.4f per yr; %.2f / %.2g", Bc["slope"], Bc["r2"], Bc["p"])),
  data.frame(quantity = "median distance-decay slope vs year (Spearman)", published = "less steep later", reproduced = sprintf("rho %+.2f, p %.2g (positive = flatter)", rho$estimate, rho$p.value)),
  data.frame(quantity = "turnover share of Jaccard dissimilarity", published = "turnover stronger", reproduced = sprintf("%.2f", mean(yr$turnover_share))),
  data.frame(quantity = "mean Q1 temperature trend (OLS r2)", published = "increase, r2 = 0.22 (+about 1 C)", reproduced = sprintf("slope %+.3f C/yr; %.2f / %.2g (HadISST substitute)", Tt["slope"], Tt["r2"], Tt["p"])),
  data.frame(quantity = "annual band temperature difference vs Jaccard dissimilarity (Spearman)", published = "rs = -0.46, p = 0.026, n = 23", reproduced = sprintf("rs %+.2f, p %.2g, n %d", sp1$estimate, sp1$p.value, nrow(cm))),
  data.frame(quantity = "temperature-latitude gradient slope vs year (Spearman)", published = "rs = 0.60, p = 0.001, n = 27", reproduced = sprintf("rs %+.2f, p %.2g, n %d", sp2$estimate, sp2$p.value, nrow(gl))))
write.csv(tab, file.path(out_dir, "A_published_vs_reproduced.csv"), row.names = FALSE)
write.csv(yr, file.path(out_dir, "A_band_similarity_by_year.csv"), row.names = FALSE); write.csv(dd, file.path(out_dir, "A_distance_decay_by_year.csv"), row.names = FALSE)
write.csv(merge(pd, gl), file.path(out_dir, "A_band_temperature_by_year.csv"), row.names = FALSE)
# Sensitivity of the headline test to the analyst's choices that the paper does not pin down.
grid <- expand.grid(K = c(2L, 3L), taxa_min_years = c(0L, 5L, 10L), rect_min_years = c(0L, 23L)); sens <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i) {
  g <- grid[i, ]; r <- repro(g$K, 60L, g$taxa_min_years, g$rect_min_years); o <- ols(r$yr$jacc_sim, r$yr$year)
  data.frame(g, taxa = r$taxa, rectangles = r$rects, slope_similarity_per_decade = 10 * o["slope"], r2 = o["r2"], p = o["p"]) }))
write.csv(sens, file.path(out_dir, "A_reproduction_sensitivity.csv"), row.names = FALSE)
print(tab, right = FALSE); print(sens)
