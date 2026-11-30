# Sensitivity: summary without the Swedish Bird Survey (the largest study) and for fish only. Same cluster bootstrap as 04.
suppressMessages(library(data.table)); R <- "docs/experimental/spatiotemporal/phase15_biotime_cells/results/"; set.seed(15)
s <- fread(paste0(R, "skill_by_study_climate_land.csv")); reg <- fread(paste0(R, "regions.csv"))[status == "kept", .(regional_level, dataset_id)]
reg[, cluster := fifelse(grepl("Swedish", dataset_id), "SBS", fifelse(grepl("French", dataset_id), "FR", fifelse(grepl("NFPD", dataset_id), "NFPD", dataset_id)))]; s <- merge(s, reg, by = "regional_level")
f <- function(d) { ids <- unique(d$cluster); sp <- split(d, d$cluster); v <- replicate(2000, mean(rbindlist(sp[sample(ids, length(ids), TRUE)])$skill)); data.table(q = d$q[1], class = d$class[1], regions = nrow(d), mean_skill = mean(d$skill), lo = unname(quantile(v, .025)), hi = unname(quantile(v, .975))) }
sub <- list(all = s, without_birds = s[regional_level != "S634"], fish_only = s[taxon == "Fish"])
o <- rbindlist(lapply(names(sub), function(n) cbind(subset = n, rbindlist(lapply(split(sub[[n]], list(sub[[n]]$q, sub[[n]]$class)), f)))))
fwrite(o, paste0(R, "sensitivity_leave_out.csv")); o[, c("mean_skill", "lo", "hi") := lapply(.SD, round, 3), .SDcols = c("mean_skill", "lo", "hi")]; print(o)
