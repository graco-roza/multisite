# 76_compare_equivalence.R: compares the equivalence tables (zetaGDUM vs gdmmTMB, gdm and zetadiv) re-run with the PRINCIPAL package (revision_final/tables/equivalence_principal) with the committed f7e115f results (revision_random/tables/eq_*.csv).
out <- list(); for (f in c("eq_coefficients", "eq_design_agreement", "eq_fitted_curves", "eq_validation_table")) { a <- read.csv(file.path("revision_random/tables", paste0(f, ".csv"))); b <- read.csv(file.path("revision_final/tables/equivalence_principal", paste0(f, ".csv")))
  num <- intersect(names(a)[sapply(a, is.numeric)], names(b)[sapply(b, is.numeric)]); same_shape <- identical(dim(a), dim(b)) && identical(names(a), names(b)); d <- if (same_shape) sapply(num, function(n) max(abs(a[[n]] - b[[n]]), na.rm = TRUE)) else NA
  out[[f]] <- data.frame(table = f, rows = nrow(a), same_shape = same_shape, n_numeric_columns = length(num), max_abs_difference = if (same_shape) max(d) else NA, worst_column = if (same_shape) names(which.max(d)) else NA) }
R <- do.call(rbind, out); print(R); write.csv(R, "revision_final/tables/equivalence_principal_vs_f7e115f.csv", row.names = FALSE)
# headline equivalence numbers (committed table, for the handover)
v <- read.csv("revision_final/tables/equivalence_principal/eq_validation_table.csv"); print(v)
