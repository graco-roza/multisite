# Cross-dataset synthesis: classification of the published findings per dataset, and headline decomposition numbers.
suppressMessages(library(data.table)); b <- "dev/benchmarks"
ds <- c("dataset2_finnish_lake_macrophytes" = "2 Lake macrophytes", "dataset3_finnish_forest_vegetation" = "3 Forest understorey", "dataset4_estuarine_fish" = "4 Estuarine fish", "dataset6_european_rivers" = "6 River invertebrates (34 basins)", "dataset7_tream" = "7 TREAM")
f <- function(d) { x <- fread(file.path(b, d, "results", "benchmark_agreement.csv")); x[, dataset := ds[[d]]]; x }
ag <- rbindlist(lapply(names(ds), f), fill = TRUE); ag[, classification := sub(" \\(new result\\)", "", classification)]
lv <- c("Retrieved", "Partially retrieved", "Contradicted", "Not directly comparable", "Not estimable"); ag[, classification := factor(classification, lv)]
tab <- dcast(ag, dataset ~ classification, fun.aggregate = length, value.var = "published_finding", drop = FALSE); tab[, total := rowSums(.SD), .SDcols = lv]
extra <- rbind(data.table(dataset = "1 Finnish birds, butterflies, moths", Retrieved = 0, `Partially retrieved` = 0, Contradicted = 0, `Not directly comparable` = 0, `Not estimable` = 3, total = 3), data.table(dataset = "5 Marine fish", Retrieved = 0, `Partially retrieved` = 0, Contradicted = 0, `Not directly comparable` = 0, `Not estimable` = 1, total = 1), use.names = TRUE, fill = TRUE)
tab <- rbind(tab, extra, fill = TRUE); tab <- tab[order(dataset)]; print(tab); fwrite(tab, file.path(b, "cross_dataset_summary.csv")); fwrite(ag[, .(dataset, published_finding, classification, numerical_evidence, caveat)], file.path(b, "benchmark_agreement_all.csv"))
cols <- c("Retrieved" = "#226B8A", "Partially retrieved" = "#A9C7D6", "Contradicted" = "#9A4D24", "Not directly comparable" = "#B8B8B8", "Not estimable" = "#505050")
m <- t(as.matrix(tab[, ..lv])); colnames(m) <- tab$dataset; dir.create(file.path(b, "figures"), showWarnings = FALSE)
for (ext in c("png", "pdf")) { if (ext == "png") png(file.path(b, "figures", "fig5_cross_dataset_synthesis.png"), 2400, 1100, res = 200) else pdf(file.path(b, "figures", "fig5_cross_dataset_synthesis.pdf"), 12, 5.5)
  par(mar = c(4, 17, 2, 1), las = 1, mgp = c(2.4, .7, 0)); barplot(m, horiz = TRUE, col = cols[lv], border = NA, xlab = "Published findings (number)", names.arg = colnames(m), cex.names = .8); legend("bottomright", lv, fill = cols[lv], border = NA, bty = "n", cex = .8); mtext("Published findings: how the model fares, by dataset", 3, .3, adj = 0, font = 2, cex = .9); dev.off() }
cat("\nDONE\n")
