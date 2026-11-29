# Dataset B (Wayman et al. 2024). Hectad (10 km) presence-absence in BA1990 and BA2010, regions = focal hectad plus its neighbours
# within 10 km (the 30 km x 30 km window used by the original code). Regional change predictors stay regional.
st11_birds_load <- function(dir = file.path(Sys.getenv("ST11_DIR"), "B_archive", "GCBcode", "Datafiles")) {
  rd <- function(f, ...) read.csv(file.path(dir, f), check.names = FALSE, ...)
  g <- sf::st_read(file.path(dir, "grid_10.shp"), quiet = TRUE); a <- rd("pa_1990_10.csv"); b <- rd("pa_2010_10.csv"); pub <- rd("data_30km.csv")
  crow <- function(d) { d[["X455"]] <- pmin(1, d[["X455"]] + d[["X910"]]); d[["X910"]] <- NULL; d }   # hooded crow merged into carrion crow, as in the original
  a <- crow(a[a$grid %in% g$grid, ]); b <- crow(b[b$grid %in% g$grid, ]); spc <- setdiff(colnames(a), "grid"); gg <- as.character(g$grid)
  cen <- sf::st_coordinates(sf::st_centroid(sf::st_geometry(g))); xy <- data.frame(xcoord = cen[, 1], ycoord = cen[, 2]); rownames(xy) <- gg
  list(grid = gg, xy = xy, pub = pub, species = spc,
       pa1 = as.matrix(a[match(gg, a$grid), spc]), pa2 = as.matrix(b[match(gg, b$grid), spc]),          # both aligned to the hectad name
       pa1_file_order = as.matrix(a[, spc]), pa2_file_order = as.matrix(b[, spc]),                       # as the original script uses them (identifier assigned by row position)
       rows_misaligned = sum(a$grid != b$grid), spec = rd("Specialisation.csv"))
}
st11_regions <- function(xy, tol = 10500) {
  g <- rownames(xy); ix <- round(xy$xcoord / 10000); iy <- round(xy$ycoord / 10000); key <- paste(ix, iy)
  lapply(seq_along(g), function(i) { m <- match(paste(ix[i] + rep(-1:1, 3), iy[i] + rep(-1:1, each = 3)), key); m <- m[!is.na(m)]; c(i, setdiff(m, i)) })
}
# Port of the original ecopart.multi (four-part Whittaker-beta change); first element of `idx` is the focal hectad.
st11_ecopart_multi <- function(d1, d2) {
  N <- nrow(d1); S <- ncol(d1); X <- colSums(d1); Y <- colSums(d2); Z <- colSums(d1 == 1 & d2 == 1)
  A1 <- mean(rowSums(d1)); A2 <- mean(rowSums(d2)); G1 <- sum(X > 0); B1 <- G1 / A1; H <- B1 / ((A2 - A1) / A1 + 1)
  D <- rbind((X * H / N / A1 - H / G1) * (X > 0 & Z == 0), (X - Z) * H / N / A1 * (X > Z & Z > 0), (-Y * H / N / A1 + H / G1) * (Y > 0 & Z == 0), (Z - Y) * H / N / A1 * (Y > Z & Z > 0))
  c(AlphaT1 = A1, GammaT1 = G1, BetaT1 = B1, AlphaT2 = A2, GammaT2 = sum(Y > 0), BetaT2 = sum(Y > 0) / A2,
    ERHomo = sum(D[1, D[1, ] < 0]), ERHete = sum(D[1, D[1, ] > 0]) + sum(D[2, ]), CRHete = sum(D[3, D[3, ] > 0]), CRHomo = sum(D[3, D[3, ] < 0]) + sum(D[4, ]))
}

# All within-region combinations of q hectads; `before` and `after` index the stacked matrix rbind(pa1, pa2).
st11_birds_combos <- function(reg, q, per_region = Inf, seed = 1L) {
  set.seed(seed)
  sets <- lapply(seq_along(reg), function(i) { h <- reg[[i]]; if (length(h) < q) return(NULL); s <- t(combn(h, q))
    if (nrow(s) > per_region) s <- s[sample.int(nrow(s), per_region), , drop = FALSE]; cbind(region = i, s) })
  m <- do.call(rbind, sets); list(region = m[, 1], sets = m[, -1, drop = FALSE])
}
# Per-taxon contributions (incidence), split by sign before aggregation; same formulas as the Phase VIII accounting. Chunked to bound memory.
st11_birds_taxa <- function(x, before, after, chunk = 20000L) {
  q <- ncol(before); S <- ncol(x); n <- nrow(before); acc <- matrix(0, S, 4, dimnames = list(colnames(x), c("loss_hom", "loss_dif", "gain_hom", "gain_dif")))
  for (st in seq(1L, n, by = chunk)) {
    r <- st:min(n, st + chunk - 1L); m <- length(r)
    ub0 <- ub1 <- g <- l <- matrix(0, m, S)
    for (i in seq_len(q)) { u <- x[before[r, i], , drop = FALSE]; v <- x[after[r, i], , drop = FALSE]; ub0 <- ub0 + u; ub1 <- ub1 + v; g <- g + (1 - u) * v; l <- l + u * (1 - v) }
    z0 <- rowSums(ub0 == q); a0 <- rowMeans(matrix(rowSums(x)[before[r, ]], m)); a1 <- rowMeans(matrix(rowSums(x)[after[r, ]], m))
    Lc <- (z0 / a0) / a1 / q; Uc <- 1 / a1
    loss <- Uc * ((ub0 == q) & (ub1 < q)) - Lc * l; gain <- Lc * g - Uc * ((ub0 < q) & (ub1 == q))
    acc[, 1] <- acc[, 1] + colSums(pmin(loss, 0)); acc[, 2] <- acc[, 2] + colSums(pmax(loss, 0)); acc[, 3] <- acc[, 3] + colSums(pmin(gain, 0)); acc[, 4] <- acc[, 4] + colSums(pmax(gain, 0))
  }
  as.data.frame(acc / n)
}
