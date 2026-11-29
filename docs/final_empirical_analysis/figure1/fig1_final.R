# ==============================================================================
# FIGURE 1 (conceptual) -- reproducible script
# Regional differentiation (A), local distinctiveness (B), environmental drivers (C)
#
# Run from this directory:   ZG_LIB6=<library with zetaGDUM> Rscript fig1_final.R
# Nothing is fitted to data. One illustrative six-site community matrix is defined
# below; every number in panels A and B is computed exactly from it, using the
# definitions implemented in zetaGDUM (zeta_lczd, expected_species_contributions).
# Panel C curves are illustrative functions constrained to C + O + H = 1.
# ==============================================================================
suppressMessages({library(ggplot2); library(dplyr); library(tidyr)})
lib <- Sys.getenv("ZG_LIB6"); if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
suppressMessages(library(zetaGDUM))

col_teal <- "#268579"; col_orange <- "#C78937"; col_purple <- "#8370B4"; col_river <- "#8EB6C8"
col_grey <- "#999999"; col_text <- "#252525"
species_col <- c("#2F4B6E", "#8FA6C4", "#5E5E5E", "#A9A9A9"); component_col <- c(col_teal, col_orange, col_purple)

# ------------------------------------------------------------------------------
# 1. Illustrative metacommunity: 6 sites x 4 occupancy-abundance types
#    (relative abundances; every site sums to 1). Site 1 = A (restricted taxa),
#    Site 5 = B (unusual dominance of a widespread taxon).
# ------------------------------------------------------------------------------
sp_names <- c("Widespread, abundant", "Widespread, scarce", "Restricted, abundant", "Restricted, variable")
comm <- matrix(c(
  0.26, 0.07, 0.38, 0.29,   # Site 1 = A
  0.47, 0.07, 0.46, 0.00,   # Site 2
  0.43, 0.04, 0.53, 0.00,   # Site 3
  0.41, 0.12, 0.00, 0.47,   # Site 4
  0.92, 0.08, 0.00, 0.00,   # Site 5 = B
  0.44, 0.11, 0.00, 0.45),  # Site 6
  nrow = 6, byrow = TRUE, dimnames = list(paste("Site", 1:6), sp_names))
n <- nrow(comm); SITE_A <- 1L; SITE_B <- 5L; K_SHOW <- 3L        # order shown in the lower network
stopifnot(all(abs(rowSums(comm) - 1) < 1e-12))
role <- ifelse(seq_len(n) == SITE_A, "A", ifelse(seq_len(n) == SITE_B, "B", ""))

# ------------------------------------------------------------------------------
# 2. Exact calculations (enumerate every k-site set; n = 6 -> at most 20 sets)
# ------------------------------------------------------------------------------
q <- comm / rowSums(comm)
set_parts <- function(S) {                       # C, O, H of one set; they sum to 1
  x <- q[S, , drop = FALSE]; shared <- colSums(x > 0) == length(S)
  mn <- apply(x, 2, min); av <- colMeans(x)
  c(C = sum(mn), O = sum(av[!shared]), H = sum((av - mn)[shared]))
}
subs <- lapply(2:n, function(k) combn(n, k, simplify = FALSE))
parts <- lapply(subs, function(L) t(vapply(L, set_parts, numeric(3))))

regional <- do.call(rbind, lapply(2:n, function(k) {           # mean over all k-site sets
  p <- colMeans(parts[[k - 1]]); data.frame(order = k, n_sets = length(subs[[k - 1]]), C = p[["C"]], O = p[["O"]], H = p[["H"]])
})); regional$sum_CVH <- regional$C + regional$O + regional$H

focal <- do.call(rbind, lapply(2:n, function(k) do.call(rbind, lapply(seq_len(n), function(i) {
  w <- vapply(subs[[k - 1]], function(S) i %in% S, logical(1)); p <- colMeans(parts[[k - 1]][w, , drop = FALSE])
  data.frame(order = k, site = i, role = role[i], n_sets = sum(w), C_focal = p[["C"]], O_focal = p[["O"]], H_focal = p[["H"]],
             U = p[["O"]] + p[["H"]])
}))))
focal <- focal |> group_by(order) |> mutate(LCZD = U / sum(U), relative_LCZD = n * U / sum(U), rank = rank(-U)) |> ungroup()

# LCBD: share of total squared distance from the centroid of Hellinger-transformed relative abundances
h <- sqrt(q); SS <- rowSums(sweep(h, 2, colMeans(h))^2); LCBD <- SS / sum(SS)
lcbd_tab <- data.frame(site = seq_len(n), role = role, SS_hellinger = SS, LCBD = LCBD, relative_LCBD = n * LCBD)

# ------------------------------------------------------------------------------
# 3. Verification (also written to figure1_verification.txt)
# ------------------------------------------------------------------------------
V <- character()
say <- function(...) V <<- c(V, sprintf(...))
say("Figure 1: numerical verification (zetaGDUM %s)", as.character(packageVersion("zetaGDUM")))
say("1. Compositional identity C + O + H = 1")
say("   max |C+O+H-1| over regional means, orders 2-%d: %.2e", n, max(abs(regional$sum_CVH - 1)))
say("   max |C+O+H-1| over every individual set: %.2e", max(unlist(lapply(parts, function(p) abs(rowSums(p) - 1)))))
say("   max |C+O+H-1| over focal (site x order) values: %.2e", max(abs(focal$C_focal + focal$O_focal + focal$H_focal - 1)))
chk <- do.call(rbind, lapply(2:n, function(k) { e <- expected_species_contributions(comm, k, "relative")
  data.frame(order = k, dC = sum(e$expected_minimum) - regional$C[k - 1], dOH = sum(e$dissimilarity) - (regional$O[k - 1] + regional$H[k - 1])) }))
say("   agreement with expected_species_contributions(): max |dC| = %.2e, max |d(O+H)| = %.2e", max(abs(chk$dC)), max(abs(chk$dOH)))
z <- zeta_lczd(comm, 2:n, "relative"); z <- z[order(z$order, z$site), ]; fo <- focal[order(focal$order, focal$site), ]
say("   agreement of focal U_i(k), shared, LCZD with zeta_lczd(): max |dU| = %.2e, |dC| = %.2e, |dLCZD| = %.2e",
    max(abs(z$expected_dissimilarity - fo$U)), max(abs(z$expected_shared - fo$C_focal)), max(abs(z$LCZD - fo$LCZD)))
say("2. LCBD vs LCZD at order 2")
lz2 <- fo$LCZD[fo$order == 2]
BC <- 1 - sapply(seq_len(n), function(j) sapply(seq_len(n), function(i) sum(pmin(q[i, ], q[j, ])))); diag(BC) <- 0
say("   LCZD(2) equals the share of mean pairwise dissimilarity (1 - sum of minima): max diff %.2e", max(abs(lz2 - rowSums(BC) / sum(BC))))
Gc <- { J <- diag(n) - 1 / n; -0.5 * J %*% (BC^2) %*% J }; lcbd_bc <- diag(Gc) / sum(diag(Gc))
say("   LCBD (Hellinger):                   %s", paste(sprintf("%.4f", LCBD), collapse = " "))
say("   LCBD (same dissimilarity, squared): %s", paste(sprintf("%.4f", lcbd_bc), collapse = " "))
say("   LCZD (k = 2):                       %s", paste(sprintf("%.4f", lz2), collapse = " "))
say("   max |LCBD - LCZD(2)| = %.4f; Spearman rho = %.3f; ranks equal: %s", max(abs(LCBD - lz2)), cor(LCBD, lz2, method = "spearman"),
    identical(rank(-LCBD), rank(-lz2)))
say("   => LCBD (centred squared distances) and LCZD(2) (mean un-squared dissimilarity) are NOT identical, even for the same dissimilarity")
say("      (max |LCBD_BC - LCZD(2)| = %.4f). The figure therefore labels the upper network 'LCBD' without an equality.", max(abs(lcbd_bc - lz2)))
say("3. Convergence at the highest order (k = N = %d; one set)", n)
uN <- fo$U[fo$order == n]
say("   U_i(N) across sites: %s ; range = %.2e; LCZD(N) = %s", paste(sprintf("%.4f", uN), collapse = " "), diff(range(uN)), paste(unique(sprintf("%.4f", fo$LCZD[fo$order == n])), collapse = ","))
UA <- fo$U[fo$site == SITE_A]; UB <- fo$U[fo$site == SITE_B]
say("4. Trajectories (focal dissimilarity U_i(k), k = 2..N)")
say("   Site A: %s", paste(sprintf("%.3f", UA), collapse = " ")); say("   Site B: %s", paste(sprintf("%.3f", UB), collapse = " "))
say("   Increase 2 -> N: A %+.3f, B %+.3f; sign(B - A) by order: %s", tail(UA, 1) - UA[1], tail(UB, 1) - UB[1], paste(sign(round(UB - UA, 10)), collapse = " "))
say("   Rank of A / B by order (1 = most distinctive): A %s ; B %s", paste(fo$rank[fo$site == SITE_A], collapse = " "), paste(fo$rank[fo$site == SITE_B], collapse = " "))

# ------------------------------------------------------------------------------
# 4. Panel C: coherent illustrative response curves (C + O + H = 1, common 0-1 scale)
# ------------------------------------------------------------------------------
xg <- seq(0, 1, length.out = 200)
logi <- function(x, m, a) 1 / (1 + exp(-a * (x - m)))
norm01 <- function(x, m, a) (logi(x, m, a) - logi(0, m, a)) / (logi(1, m, a) - logi(0, m, a))
Oc <- 0.08 + 0.40 * norm01(xg, 0.50, 7)           # occupancy-associated dissimilarity: increasing
Hc <- 0.22 - 0.16 * norm01(xg, 0.50, 7)           # abundance heterogeneity: decreasing
Cc <- 1 - Oc - Hc                                  # shared abundance follows from the closure
say("5. Panel C curves")
say("   max |C+O+H-1| = %.2e; range C [%.2f, %.2f], O [%.2f, %.2f], H [%.2f, %.2f]", max(abs(Cc + Oc + Hc - 1)), min(Cc), max(Cc), min(Oc), max(Oc), min(Hc), max(Hc))
say("   C strictly decreasing: %s; O strictly increasing: %s; H strictly decreasing: %s; all in [0,1]: %s",
    all(diff(Cc) < 0), all(diff(Oc) > 0), all(diff(Hc) < 0), all(c(Cc, Oc, Hc) >= 0 & c(Cc, Oc, Hc) <= 1))
curves_c <- data.frame(x = xg, C = Cc, O = Oc, H = Hc)

# ------------------------------------------------------------------------------
# 5. Drawing helpers and layout (approved design; coordinates unchanged)
# ------------------------------------------------------------------------------
circ <- function(d, r = "radius", nn = 60) { th <- seq(0, 2 * pi, length.out = nn); d$.id <- seq_len(nrow(d))
  rad <- if (is.character(r)) d[[r]] else rep(r, nrow(d)); out <- d[rep(seq_len(nrow(d)), each = nn), , drop = FALSE]
  out$px <- out$x + rep(rad, each = nn) * rep(cos(th), nrow(d)); out$py <- out$y + rep(rad, each = nn) * rep(sin(th), nrow(d)); out }
uniq <- function(v) rgb(round(235 - 67 * v), round(229 - 149 * v), round(218 - 164 * v), maxColorValue = 255)
quadratic <- function(p0, p1, p2, nn = 100) { t <- seq(0, 1, length.out = nn); tibble(x = (1 - t)^2 * p0[1] + 2 * (1 - t) * t * p1[1] + t^2 * p2[1], y = (1 - t)^2 * p0[2] + 2 * (1 - t) * t * p1[2] + t^2 * p2[2]) }
arr <- grid::arrow(length = grid::unit(1.4, "mm"), type = "open")

## Panel A -- community grid (6 sites) and exact compositional contributions
sp <- tibble(y = c(27, 41, 55, 69), colour = species_col, label = sp_names)
cp <- expand.grid(species = 1:4, site = 1:n) |> mutate(abundance = q[cbind(site, species)], x = 92 + (site - 1) * 15, y = sp$y[species], radius = 5.5 * sqrt(abundance), colour = species_col[species])
comp <- regional |> filter(order %in% 2:4) |> pivot_longer(c(C, O, H), names_to = "component", values_to = "proportion") |>
  mutate(component = factor(component, c("C", "O", "H"))) |> arrange(order, component) |> group_by(order) |>
  mutate(xmax = 34 + 130 * cumsum(proportion), xmin = xmax - 130 * proportion, ymin = 90 + (order - 2) * 12, ymax = ymin + 8,
         colour = component_col[as.integer(component)]) |> ungroup()
leg <- tibble(x = c(6, 58, 118), colour = component_col, label = c("Shared abundance", "Occupancy-associated", "Abundance heterogeneity"))
sp_poly <- circ(mutate(sp, x = 12), 2.8); cp_poly <- circ(filter(cp, abundance > 0))
ab_lab <- tibble(x = 92 + (c(SITE_A, SITE_B) - 1) * 15, y = 76.5, label = c("A", "B"), colour = c(col_orange, col_purple))

## Panel B -- river geometry (unchanged), colours from actual local distinctiveness
river <- bind_rows(bind_rows(quadratic(c(5, 17), c(12, 36), c(22, 40)), tibble(x = 38, y = 64)) |> mutate(branch = 1), tibble(x = c(32, 22), y = c(17, 40), branch = 2),
  tibble(x = c(49, 54, 38), y = c(17, 40, 64), branch = 3), tibble(x = c(74, 54), y = c(17, 40), branch = 4),
  quadratic(c(38, 64), c(49, 79), c(39, 94)) |> mutate(branch = 5)) |> mutate(lw = ifelse(branch == 5, .9, .5))
net_xf <- function(d, X0, Y0, id) d |> mutate(x = X0 + .55 * x, y = Y0 + .55 * y, panel = id)
river_all <- bind_rows(net_xf(river, 200, 22, "LCBD"), net_xf(river, 200, 88, "LCZD")) |> mutate(group = interaction(panel, branch))
sc <- tibble(site = 1:6, x = c(5, 32, 49, 74, 38, 39), y = c(17, 17, 17, 17, 64, 94))
rel_up <- n * LCBD                                           # relative LCBD (mean 1)
rel_lo <- fo$relative_LCZD[fo$order == K_SHOW]               # relative LCZD at k = K_SHOW (mean 1)
mm <- function(r) (r - min(r)) / (max(r) - min(r))           # min-max within each network
ns <- bind_rows(net_xf(sc, 200, 22, "LCBD") |> mutate(value = mm(rel_up)), net_xf(sc, 200, 88, "LCZD") |> mutate(value = mm(rel_lo))) |>
  mutate(colour = uniq(value), radius = 2.8 + 1.6 * value)
fs <- ns |> filter(site %in% c(SITE_A, SITE_B)) |> mutate(focal = ifelse(site == SITE_A, "A", "B"), fcol = ifelse(site == SITE_A, col_orange, col_purple))
ns_poly <- circ(ns); fs_poly <- circ(fs, 5)

## Panel B -- exact focal trajectories U_i(k), k = 2..N (no smoothing, no Bezier)
tr <- focal |> filter(site %in% c(SITE_A, SITE_B)) |> mutate(site_lab = ifelse(site == SITE_A, "A", "B"))
rng <- range(tr$U); pad <- 0.06 * diff(rng); lo <- rng[1] - pad; hi <- rng[2] + pad
tx <- function(k) 292 + (k - 2) / (n - 2) * 74; ty <- function(v) 124 - (v - lo) / (hi - lo) * 86
tr <- tr |> mutate(px = tx(order), py = ty(U), colour = ifelse(site == SITE_A, col_orange, col_purple))
ticks <- tibble(k = 2:n, x = tx(2:n), lab = c(as.character(2:(n - 1)), "N"))

## Panel C -- environmental spread and position (unchanged illustrations)
sx <- function(v) 76 + (v - 12) * .716
env <- tibble(y = c(178, 190, 229, 241), colour = rep(c("#3E5C85", "#9AA3A8"), 2), vals = list(c(55, 73, 91), c(25, 73, 121), c(25, 43, 61), c(99, 117, 135)))
ep <- env |> unnest_longer(vals) |> mutate(x = sx(vals), id = row_number())
er <- ep |> group_by(y, colour) |> summarise(xmin = min(x), xmax = max(x), pos = mean(x), .groups = "drop"); ep_poly <- circ(ep, 3.4)
bx <- function(xmin, xmax, ymin, ymax, r = 4, nn = 20) { cn <- tibble(cx = c(xmax - r, xmax - r, xmin + r, xmin + r), cy = c(ymin + r, ymax - r, ymax - r, ymin + r), st = c(-90, 0, 90, 180))
  bind_rows(lapply(1:4, function(i) { th <- seq(cn$st[i], cn$st[i] + 90, length.out = nn) * pi / 180; tibble(x = cn$cx[i] + r * cos(th), y = cn$cy[i] + r * sin(th)) })) }
box <- bx(6, 48, 186, 208)
rpx <- c(214, 268, 322); rw <- 40; rtop <- 190; rh <- 30                 # response plots: common 0-1 vertical scale
mkc <- function(v, x0, id, col) tibble(x = x0 + xg * rw, y = rtop + (1 - v) * rh, component = id, colour = col)
rc <- bind_rows(mkc(Cc, rpx[1], "C", col_teal), mkc(Oc, rpx[2], "O", col_orange), mkc(Hc, rpx[3], "H", col_purple))
rax <- tibble(x = rpx, y = rtop, w = rw, h = rh)
rlab <- tibble(x = rpx + 20, y = 227, label = c("Shared\nabundance", "Occupancy-\nassociated", "Abundance\nheterogeneity"), colour = component_col)

# ------------------------------------------------------------------------------
# 6. Figure
# ------------------------------------------------------------------------------
p <- ggplot() +
  # A
  annotate("text", x = 8, y = 8, label = "A. Regional differentiation", hjust = 0, size = 3.5, fontface = "bold", colour = col_text) +
  annotate("text", x = 88, y = 17, label = "Occupancy and abundance", size = 2.6, colour = col_text) +
  geom_polygon(data = sp_poly, aes(x = px, y = py, group = .id, fill = colour), colour = NA) +
  geom_text(data = sp, aes(x = 18, y = y, label = label), hjust = 0, size = 2.4, colour = col_text) +
  geom_polygon(data = cp_poly, aes(x = px, y = py, group = .id, fill = colour), colour = NA) +
  geom_segment(data = filter(cp, abundance == 0), aes(x = x - 2.2, xend = x + 2.2, y = y, yend = y), colour = "#AAAAAA", linewidth = .3) +
  geom_text(data = ab_lab, aes(x = x, y = y, label = label, colour = colour), size = 2.3, fontface = "bold") +
  annotate("segment", x = 100, xend = 100, y = 77, yend = 85, colour = col_grey, linewidth = .35, arrow = arr) +
  geom_text(data = tibble(y = c(94, 106, 118), label = paste0("k = ", 2:4)), aes(x = 8, y = y, label = label), hjust = 0, size = 2.6, colour = col_text) +
  geom_rect(data = comp, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = colour), colour = NA) +
  geom_rect(data = leg, aes(xmin = x, xmax = x + 6, ymin = 131, ymax = 137, fill = colour), colour = NA) +
  geom_text(data = leg, aes(x = x + 9, y = 134, label = label), hjust = 0, size = 2.1, colour = col_text) +
  # B
  annotate("text", x = 192, y = 8, label = "B. Local distinctiveness", hjust = 0, size = 3.5, fontface = "bold", colour = col_text) +
  annotate("text", x = 222, y = 17, label = "LCBD", size = 2.8, fontface = "bold", colour = col_text) +
  annotate("text", x = 222, y = 82, label = sprintf("LCZD (k = %d)", K_SHOW), size = 2.8, fontface = "bold", colour = col_text) +
  geom_path(data = river_all, aes(x = x, y = y, group = group, linewidth = lw), colour = col_river, lineend = "round", linejoin = "round") + scale_linewidth_identity() +
  geom_polygon(data = ns_poly, aes(x = px, y = py, group = .id, fill = colour), colour = "white", linewidth = .25) +
  geom_polygon(data = fs_poly, aes(x = px, y = py, group = .id, colour = fcol), fill = NA, linewidth = .3) +
  geom_text(data = filter(fs, focal == "A"), aes(x = x - 8, y = y - 5, label = focal, colour = fcol), size = 2.7, fontface = "bold") +
  geom_text(data = filter(fs, focal == "B"), aes(x = x + 8, y = y + 1, label = focal, colour = fcol), size = 2.7, fontface = "bold") +
  geom_rect(data = tibble(ymin = 112 + (0:5) * 4.2, colour = uniq(rev(seq(0, 1, length.out = 6)))), aes(xmin = 259, xmax = 265, ymin = ymin, ymax = ymin + 4.2, fill = colour), colour = NA) +
  annotate("text", x = 268, y = 114.5, label = "High", hjust = 0, size = 2.2, colour = col_text) + annotate("text", x = 268, y = 135, label = "Low", hjust = 0, size = 2.2, colour = col_text) +
  annotate("text", x = 262, y = 100, label = "Relative local", size = 2.2, colour = col_text) + annotate("text", x = 262, y = 105, label = "distinctiveness", size = 2.2, colour = col_text) +
  annotate("segment", x = 246, xend = 276, y = 82, yend = 82, colour = col_grey, linewidth = .35, arrow = arr) +
  annotate("segment", x = 292, xend = 292, y = 38, yend = 124, colour = col_grey, linewidth = .3) + annotate("segment", x = 292, xend = 366, y = 124, yend = 124, colour = col_grey, linewidth = .3) +
  annotate("segment", x = tx(K_SHOW), xend = tx(K_SHOW), y = 38, yend = 124, colour = col_grey, linewidth = .25, linetype = "dashed", alpha = .6) +
  geom_path(data = tr, aes(x = px, y = py, group = site, colour = colour), linewidth = .8, lineend = "round", linejoin = "round") +
  geom_point(data = tr, aes(x = px, y = py, colour = colour), size = 1.3) +
  geom_text(data = ticks, aes(x = x, y = 130, label = lab), size = 2.4, colour = col_text) +
  annotate("text", x = tx(5), y = ty(UB[4]) + 7, label = "Site B", size = 2.5, colour = col_purple) +
  annotate("text", x = tx(4), y = ty(UA[3]) - 6, label = "Site A", size = 2.5, colour = col_orange) +
  annotate("text", x = 284, y = 81, label = "Focal dissimilarity", angle = 90, size = 2.5, colour = col_text) +
  annotate("text", x = 329, y = 139, label = "Zeta order", size = 2.7, colour = col_text) +
  # C
  annotate("text", x = 8, y = 152, label = "C. Environmental drivers of compositional differentiation", hjust = 0, size = 3.5, fontface = "bold", colour = col_text) +
  annotate("segment", x = 27, xend = 27, y = 165, yend = 184, colour = col_grey, linewidth = .35, arrow = arr) +
  geom_polygon(data = box, aes(x = x, y = y), fill = "#F3F3F3", colour = "#BBBBBB", linewidth = .35) +
  annotate("text", x = 27, y = 197, label = "MS-GDUM", size = 3.2, fontface = "bold", colour = col_text) +
  geom_segment(data = tibble(x = c(48, 58, 58, 58), xend = c(58, 58, 66, 66), y = c(197, 183, 183, 230), yend = c(197, 230, 183, 230)), aes(x = x, xend = xend, y = y, yend = yend), colour = col_grey, linewidth = .35) +
  annotate("text", x = 76, y = 167, label = "Environmental spread", hjust = 0, size = 2.9, fontface = "bold", colour = col_text) +
  annotate("text", x = 76, y = 218, label = "Environmental position", hjust = 0, size = 2.9, fontface = "bold", colour = col_text) +
  geom_segment(data = env, aes(x = 76, xend = 182, y = y, yend = y), colour = col_grey, alpha = .5, linewidth = .3) +
  geom_segment(data = er, aes(x = xmin, xend = xmax, y = y, yend = y, colour = colour), linewidth = .9) +
  geom_polygon(data = ep_poly, aes(x = px, y = py, group = id, fill = colour), colour = "white", linewidth = .2) +
  geom_segment(data = er, aes(x = pos, xend = pos, y = y + 4.2, yend = y + 7), colour = col_text, linewidth = .35) +
  geom_text(data = tibble(x = c(76, 182, 76, 182), y = c(202, 202, 251, 251), label = c("Low", "High", "Low", "High"), h = c(0, 1, 0, 1)), aes(x = x, y = y, label = label, hjust = h), size = 2.3, colour = col_text) +
  annotate("text", x = 129, y = 202, label = "Same position, different spread", size = 2.4, colour = col_text) +
  annotate("text", x = 129, y = 251, label = "Same spread, different position", size = 2.4, colour = col_text) +
  geom_segment(data = tibble(x = c(188, 196, 188, 196), xend = c(196, 196, 196, 196), y = c(183, 183, 230, 230), yend = c(183, 230, 230, 230)), aes(x = x, xend = xend, y = y, yend = yend), colour = col_grey, linewidth = .35) +
  annotate("segment", x = 196, xend = 207, y = 206, yend = 206, colour = col_grey, linewidth = .35, arrow = arr) +
  annotate("text", x = 288, y = 178, label = "Component-specific responses", size = 2.9, fontface = "bold", colour = col_text) +
  geom_segment(data = rax, aes(x = x, xend = x, y = y, yend = y + h), colour = col_grey, alpha = .6, linewidth = .3) +
  geom_segment(data = rax, aes(x = x, xend = x + w, y = y + h, yend = y + h), colour = col_grey, alpha = .6, linewidth = .3) +
  geom_path(data = rc, aes(x = x, y = y, group = component, colour = colour), linewidth = .8, lineend = "round") +
  geom_text(data = rlab, aes(x = x, y = y, label = label, colour = colour), size = 2.3, lineheight = .9, vjust = 0.5) +
  annotate("text", x = 288, y = 241, label = "Environmental gradient", size = 2.6, colour = col_text) +
  annotate("text", x = 211, y = rtop, label = "1", hjust = 1, size = 2.1, colour = col_grey) + annotate("text", x = 211, y = rtop + rh, label = "0", hjust = 1, size = 2.1, colour = col_grey) +
  scale_fill_identity() + scale_colour_identity() + scale_y_reverse() +
  coord_fixed(ratio = 1, xlim = c(0, 372), ylim = c(258, 0), expand = FALSE, clip = "off") +
  theme_void(base_family = "sans") + theme(plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(6, 6, 6, 6))

# ------------------------------------------------------------------------------
# 7. Outputs
# ------------------------------------------------------------------------------
W <- 180; H <- 132
ggsave("Figure1.pdf", p, width = W, height = H, units = "mm", device = cairo_pdf)
ggsave("Figure1.svg", p, width = W, height = H, units = "mm", device = svglite::svglite)
ggsave("Figure1.png", p, width = W, height = H, units = "mm", dpi = 600, bg = "white")

write.csv(data.frame(site = rownames(comm), role = role, comm, check.names = FALSE), "figure1_community_matrix.csv", row.names = FALSE)
write.csv(regional, "figure1_regional_components.csv", row.names = FALSE)
write.csv(lcbd_tab, "figure1_LCBD.csv", row.names = FALSE)
write.csv(fo |> rename(focal_dissimilarity_U = U), "figure1_focal_LCZD_components.csv", row.names = FALSE)
writeLines(V, "figure1_verification.txt")
cat(V, sep = "\n")
