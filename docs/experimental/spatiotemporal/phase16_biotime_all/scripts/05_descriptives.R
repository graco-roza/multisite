# Exploratory descriptives for the meta-analysis: skill by realm and taxon, estimability by structure, rank correlations with study descriptors (no tests, no pooled claim).
suppressMessages(library(data.table)); R <- "docs/experimental/spatiotemporal/phase16_biotime_all/results/"; tag <- Sys.getenv("P16_TAG", "b300")
st <- fread(paste0(R, "study_structure.csv"))[eligible == TRUE]; imp <- fread(paste0(R, "joint_importance_", tag, ".csv")); stat <- fread(paste0(R, "joint_status_", tag, ".csv"))
sk <- unique(imp[weighting == "balanced" & adjust == TRUE & class %in% c("spatial", "temporal", "mixed"), .(regional_level, q, class, skill)]); w <- dcast(sk, regional_level + q ~ class, value.var = "skill"); tab <- merge(w, st, by = "regional_level")
est <- merge(st[, .(regional_level, realm, taxon, years, share_cells_repeated)], unique(stat[, .(regional_level, q, status)])[status == "ok"], by = "regional_level")
cat("Estimability: studies fitted, and fitted with a temporal class, by q\n"); print(dcast(sk[, .N, .(q, class)], q ~ class, value.var = "N"))
a <- rbind(tab[q == 2, .(class = "spatial", skill = spatial, realm, taxon)], tab[q == 2, .(class = "temporal", skill = temporal, realm, taxon)], tab[q == 2, .(class = "mixed", skill = mixed, realm, taxon)])[is.finite(skill)]
by_realm <- a[, .(studies = .N, median = round(median(skill), 3), mean = round(mean(skill), 3), share_positive = round(mean(skill > 0), 2)), .(realm, class)][order(realm, class)]; fwrite(by_realm, paste0(R, "descriptives_by_realm_q2_", tag, ".csv")); print(by_realm)
by_taxon <- a[, .(studies = .N, median = round(median(skill), 3), share_positive = round(mean(skill > 0), 2)), .(taxon, class)][studies >= 4][order(taxon, class)]; fwrite(by_taxon, paste0(R, "descriptives_by_taxon_q2_", tag, ".csv")); print(by_taxon)
dsc <- c("years", "cells", "cell_years", "share_cells_repeated", "extent_km", "species", "samples_mean", "richness_mean", "richness_effort_r", "duration")
cr <- rbindlist(lapply(c("spatial", "temporal", "mixed"), function(cl) rbindlist(lapply(dsc, function(d) { z <- tab[q == 2 & is.finite(get(cl)) & is.finite(get(d))]; data.table(class = cl, descriptor = d, n = nrow(z), spearman = round(cor(z[[cl]], z[[d]], method = "spearman"), 2)) }))))
fwrite(cr, paste0(R, "descriptor_correlations_q2_", tag, ".csv")); print(dcast(cr, descriptor ~ class, value.var = "spearman"))
