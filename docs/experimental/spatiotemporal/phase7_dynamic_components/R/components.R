# Components of two sites at two dates. x1, y1 are site rows at the first date, x2, y2 at the second
# (pairs by taxa, logical). Sorensen change follows Tatsumi et al. (2021): d1 = 2A + B before, d2 after.
st7_pair <- function(x1, y1, x2, y2) {
  s <- function(m) rowSums(m + 0)
  A1 <- s(x1 & y1); A2 <- s(x2 & y2)
  bx1 <- s(x1 & !y1); by1 <- s(y1 & !x1); bx2 <- s(x2 & !y2); by2 <- s(y2 & !x2)
  B1 <- bx1 + by1; B2 <- bx2 + by2; d1 <- 2 * A1 + B1; d2 <- 2 * A2 + B2
  n1 <- x1 + y1; n2 <- x2 + y2; kept <- (x1 & x2) + (y1 & y2)
  d <- function(x, y, z) s(n1 == x & n2 == y & kept == z)
  t1 <- d(1, 0, 0); t2 <- d(2, 0, 0); t3 <- d(2, 1, 1); t4 <- d(0, 1, 0); t5 <- d(0, 2, 0); t6 <- d(1, 2, 1); h <- d(1, 1, 0)
  # Coefficients G/B and G/A written without dividing by A or B, so A = 0 or B = 0 stay defined.
  gB <- 2 * A1 / (d1 * d2); gA <- 2 * B1 / (d1 * d2)
  four <- cbind(loss_hom = -gB * (t1 + h), loss_dif = gA * t2 + (gA + gB) * t3,
                gain_dif = gB * (t4 + h), gain_hom = -gA * t5 - (gA + gB) * t6)
  # Simpson turnover M / (A + M), M the smaller unique count. The quotient step is Tatsumi's. M is not
  # linear in events, so its change is averaged over the two orders (losses first, gains first).
  low <- function(x, y) pmin(s(x & !y), s(y & !x))
  M1 <- pmin(bx1, by1); M2 <- pmin(bx2, by2); e1 <- A1 + M1; e2 <- A2 + M2
  Ml <- low(x1 & x2, y1 & y2); Mg <- low(x1 | x2, y1 | y2)
  lossM <- (Ml - M1 + M2 - Mg) / 2; gainM <- (Mg - M1 + M2 - Ml) / 2
  turn_loss <- (A1 * lossM + M1 * (t2 + t3)) / (e1 * e2); turn_gain <- (A1 * gainM - M1 * (t5 + t6)) / (e1 * e2)
  loss <- four[, 1] + four[, 2]; gain <- four[, 3] + four[, 4]
  ok <- s(x1) > 0 & s(y1) > 0 & s(x2) > 0 & s(y2) > 0
  cross <- cbind(turnover_loss = turn_loss, turnover_gain = turn_gain,
                 nestedness_loss = loss - turn_loss, nestedness_gain = gain - turn_gain)
  cross[!ok, ] <- NA; four[d1 == 0 | d2 == 0, ] <- NA
  list(four = four, cross = cross, six = cbind(t1, t2, t3, t4, t5, t6, h),
       sorensen = cbind(B1 / d1, B2 / d2), turnover = ifelse(ok, M1 / e1, NA) |> cbind(ifelse(ok, M2 / e2, NA)))
}
# One site at two dates (Legendre 2019): Sorensen change = loss + gain.
st7_local <- function(a, b) {
  P <- rowSums(a & b); L <- rowSums(a & !b); G <- rowSums(b & !a); d <- 2 * P + L + G; d[d == 0] <- NA
  cbind(loss = L / d, gain = G / d)
}
st7_data <- function(p, type = c("spatial", "temporal", "spatiotemporal"), budget = 128L, lag = NULL, seed = 15L) {
  type <- match.arg(type)
  su <- st5_support(p, c(spatial = "spatial", temporal = "local", spatiotemporal = "change")[[type]],
                    budget = if (type == "temporal") Inf else budget, lag = if (type == "spatial") NULL else lag, seed = seed)
  r <- st5_responses(p, su, FALSE)
  z <- st5_extract(r, if (type == "temporal") "site_temporal_presence" else "incidence", FALSE)
  a <- do.call(rbind, z$rows$a); g <- function(i) p$x[i, , drop = FALSE]
  if (type == "spatial") z$phi <- cbind(turnover = r$before[, "turnover"], nestedness = r$before[, "nestedness"])
  else { b <- do.call(rbind, z$rows$b)
    if (type == "temporal") z$phi <- st7_local(g(a[, 1]), g(b[, 1])) else {
      k <- st7_pair(g(a[, 1]), g(a[, 2]), g(b[, 1]), g(b[, 2]))
      z$phi <- k$four; z$cross <- k$cross; z$initial_turnover <- k$turnover[, 1] } }
  if (type == "spatiotemporal") stopifnot(max(abs(rowSums(z$phi) - (z$y - z$baseline)), na.rm = TRUE) < 1e-10,
    max(abs(rowSums(z$cross) - rowSums(z$phi)), na.rm = TRUE) < 1e-10) else
    stopifnot(max(abs(rowSums(z$phi) - z$y), na.rm = TRUE) < 1e-10)
  z
}
