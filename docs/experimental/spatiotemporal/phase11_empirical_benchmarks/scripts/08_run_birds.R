# B. ST-MS-GDUM dynamic accounting inside the original 30 km regions: all combinations of q hectads of a region, matched in the two atlas periods.
source("docs/experimental/spatiotemporal/phase8_dynamic_zeta/scripts/common.R")
for (f in c("bird_input")) source(file.path("docs/experimental/spatiotemporal/phase11_empirical_benchmarks/R", paste0(f, ".R")))
out <- "docs/experimental/spatiotemporal/phase11_empirical_benchmarks/results/"
b <- st11_birds_load(); reg <- st11_regions(b$xy); N <- length(b$grid); comp <- st8_components
spq <- b$spec$Quartile[match(b$species, b$spec$speccode)]; res <- list(); regs <- list(); spp <- list()
for (align in c("by_name", "by_row_position")) for (q in c(2L, 3L, 4L, 6L)) {
  x <- if (align == "by_name") rbind(b$pa1, b$pa2) else rbind(b$pa1_file_order, b$pa2_file_order); x <- (x > 0) * 1
  cb <- st11_birds_combos(reg, q); bf <- cb$sets; af <- bf + N
  z <- st8_account(x, bf, af, "incidence"); ok <- complete.cases(z$four); phi <- z$four[ok, , drop = FALSE]; e <- z$endpoint[ok, , drop = FALSE]; rg <- cb$region[ok]
  rm_ <- rowsum(cbind(phi, D0 = e[, "D0"], D1 = e[, "D1"], a0 = e[, "alpha0"], a1 = e[, "alpha1"], Z0 = e[, "Z0"], Z1 = e[, "Z1"]), rg) / as.vector(table(rg))
  H <- -(rm_[, "loss_hom"] + rm_[, "gain_hom"]); F <- rm_[, "loss_dif"] + rm_[, "gain_dif"]
  res[[length(res) + 1]] <- data.frame(alignment = align, q = q, regions = nrow(rm_), combinations = length(rg), D0 = mean(rm_[, "D0"]), D1 = mean(rm_[, "D1"]),
    net = mean(F - H), net_se = sd(F - H) / sqrt(length(H)), share_regions_homogenising = mean(F - H < 0), gross_hom = mean(H), gross_dif = mean(F),
    loss_hom = mean(rm_[, 1]), loss_dif = mean(rm_[, 2]), gain_hom = mean(rm_[, 3]), gain_dif = mean(rm_[, 4]),
    richness0 = mean(rm_[, "a0"]), richness1 = mean(rm_[, "a1"]), raw_zeta0 = mean(rm_[, "Z0"]), raw_zeta1 = mean(rm_[, "Z1"]),
    max_identity_error = max(abs(rowSums(phi) - (e[, "D1"] - e[, "D0"]))), signs_ok = all(phi[, 1] <= 1e-12 & phi[, 3] <= 1e-12 & phi[, 2] >= -1e-12 & phi[, 4] >= -1e-12))
  if (align == "by_name") {
    regs[[length(regs) + 1]] <- data.frame(q = q, region = b$grid[as.integer(rownames(rm_))], rm_[, c(comp, "D0", "D1")])
    sp <- st11_birds_taxa(x, bf[ok, , drop = FALSE], af[ok, , drop = FALSE])
    spp[[length(spp) + 1]] <- data.frame(q = q, species = b$species, quartile = spq, sp)
  }
}
data.table::fwrite(do.call(rbind, res), paste0(out, "B_change_components.csv")); data.table::fwrite(do.call(rbind, regs), paste0(out, "B_region_components.csv"))
sp <- do.call(rbind, spp); data.table::fwrite(sp, paste0(out, "B_species_parts.csv"))
qs <- aggregate(cbind(loss_hom, loss_dif, gain_hom, gain_dif) ~ q + quartile, sp, sum); qs$gross_hom <- -(qs$loss_hom + qs$gain_hom); qs$gross_dif <- qs$loss_dif + qs$gain_dif
qs$n_species <- as.vector(table(spq)[qs$quartile]); data.table::fwrite(qs, paste0(out, "B_specialisation_quartiles.csv"))
print(do.call(rbind, res)[, c("alignment", "q", "net", "gross_hom", "gross_dif", "loss_hom", "loss_dif", "gain_hom", "gain_dif", "max_identity_error", "signs_ok")]); print(qs[qs$q == 2, ])
