# Collects the observed values and the two null envelopes of every all-pairs run into one table.
suppressMessages(library(data.table))
fs <- list.files(".", "^null_envelope_(permute_dates|stationary)_.*\\.csv$", recursive = TRUE, full.names = TRUE); mf <- grep("permute_dates_model_", fs, value = TRUE); fs <- setdiff(fs, mf)
x <- rbindlist(lapply(fs, function(f) { b <- basename(f); ty <- sub("^null_envelope_(permute_dates|stationary)_.*", "\\1", b); run <- sub("^null_envelope_(permute_dates|stationary)_(.*)\\.csv$", "\\2", b); run <- sub("^permute_dates_model_", "", run)
  d <- fread(f); d[, `:=`(dataset = sub("^\\./(dataset[0-9]+)_.*", "\\1", f), run = run, null = ty)] }), fill = TRUE)
x <- x[!grepl("\\[", quantity)]; x[, dataset := sub("^\\./(dataset[0-9]+)_.*", "\\1", dataset)]; x[, verdict := fifelse(inside, "inside", fifelse(observed > null_upper, "above", "below"))]
fwrite(x, "null_comparison_all.csv")
mm <- rbindlist(lapply(mf, function(f) { d <- fread(f); d[, `:=`(dataset = sub("^\\./(dataset[0-9]+)_.*", "\\1", f), run = sub("^null_envelope_permute_dates_model_(.*)\\.csv$", "\\1", basename(f)))] }))
mm <- mm[quantity %in% c("D2_env", "R2_env_A", "G_env", "prop_cancel", "G_env_share_of_A")][, verdict := fifelse(inside, "inside", fifelse(observed > null_upper, "above", "below"))]; fwrite(mm, "null_comparison_model.csv"); print(mm[, .(dataset, run, quantity, observed = round(observed, 4), null_mean = round(null_mean, 4), verdict)])
w <- dcast(x[quantity %in% c("N", "A", "C", "N_lag_slope", "A_lag_slope", "C_lag_slope", "H", "F")], dataset + run + quantity ~ null, value.var = c("observed", "verdict", "position"))
print(w[, .(dataset, run, quantity, observed = round(observed_permute_dates, 4), vs_permutation = verdict_permute_dates, vs_stationary = verdict_stationary)], nrows = 300)
