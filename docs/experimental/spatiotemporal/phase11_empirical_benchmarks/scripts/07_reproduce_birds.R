# B. Reproduce the original taxonomic regional analysis (four-part Whittaker-beta partition within 30 km regions).
source("docs/experimental/spatiotemporal/phase11_empirical_benchmarks/R/bird_input.R")
b <- st11_birds_load(); reg <- st11_regions(b$xy); out <- "docs/experimental/spatiotemporal/phase11_empirical_benchmarks/results/"
cat("hectads", length(b$grid), " regions", sum(lengths(reg) > 1), " published regions", nrow(b$pub), " hectads whose row differs between the two period files:", b$rows_misaligned, "\n")
run <- function(P1, P2) { res <- t(sapply(seq_along(reg), function(i) if (length(reg[[i]]) < 2) rep(NA_real_, 10) else st11_ecopart_multi(P1[reg[[i]], , drop = FALSE], P2[reg[[i]], , drop = FALSE])))
  r <- data.frame(grid = b$grid, res); r$BetaCha <- r$BetaT2 - r$BetaT1; r[complete.cases(r), ] }
variants <- list(as_archived_by_row_position = run(b$pa1_file_order, b$pa2_file_order), aligned_by_hectad_name = run(b$pa1, b$pa2))
keys <- c("AlphaT1", "GammaT1", "BetaT1", "AlphaT2", "GammaT2", "BetaT2", "BetaCha", "ERHomo", "ERHete", "CRHete", "CRHomo")
cmp <- do.call(rbind, lapply(names(variants), function(v) { m <- merge(variants[[v]], b$pub, by = "grid", suffixes = c("", "_pub")); m$BetaCha_pub <- m$BetaT2_pub - m$BetaT1_pub
  do.call(rbind, lapply(keys, function(k) data.frame(variant = v, quantity = k, regions = nrow(m), reproduced_mean = mean(m[[k]]), published_mean = mean(m[[paste0(k, "_pub")]]),
    share_exact = mean(abs(m[[k]] - m[[paste0(k, "_pub")]]) < 1e-8), correlation = cor(m[[k]], m[[paste0(k, "_pub")]])))) }))
write.csv(cmp, paste0(out, "B_published_vs_reproduced.csv"), row.names = FALSE)
summ <- do.call(rbind, lapply(names(variants), function(v) { r <- variants[[v]]; data.frame(variant = v, regions = nrow(r), share_homogenising = mean(r$BetaCha < 0), BetaCha = mean(r$BetaCha), BetaCha_se = sd(r$BetaCha) / sqrt(nrow(r)),
  ERHomo = mean(r$ERHomo), CRHomo = mean(r$CRHomo), ERHete = mean(r$ERHete), CRHete = mean(r$CRHete)) }))
write.csv(summ, paste0(out, "B_original_summary.csv"), row.names = FALSE); print(cmp[cmp$quantity %in% c("AlphaT1", "BetaCha", "CRHomo", "ERHete"), ]); print(summ)
