args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
root <- args[[1L]]
planned <- list(dune = c(2L, 3L, 5L), southwest = c(2L, 3L, 5L, 8L),
                ausplots = c(2L, 3L, 5L, 8L), epa = c(2L, 3L, 5L, 8L))
expected_models <- function(dataset, order) {
  models <- c("MS-GDM", "MS-GDUM", "Random forest", "Boosted trees")
  if (order == 2L) models <- c(models, "GDM")
  if (dataset != "southwest") models <- c(models, "Coherent MS-GDUM")
  if (dataset == "epa") {
    models <- c(models, "MS-GDUM nutrients", "MS-GDUM relaxed spread",
                "MS-GDUM ridge 1e-04", "MS-GDUM ridge 0.01")
  }
  models
}
problem <- character()
for (dataset in names(planned)) {
  for (order in planned[[dataset]]) {
    for (split in seq_len(30)) {
      label <- sprintf("%s-k%d-s%02d", dataset, order, split)
      file <- file.path(root, dataset, paste0(label, ".rds"))
      if (!file.exists(file)) {
        problem <- c(problem, paste(label, "checkpoint missing"))
        next
      }
      result <- readRDS(file)
      scored <- result$scores$model[result$scores$component == "total"]
      absent <- setdiff(expected_models(dataset, order), scored)
      if (length(absent)) {
        problem <- c(problem, paste(label, "model missing", paste(absent, collapse = ", ")))
      }
      if (!all(vapply(result$coverage, function(z) nrow(z$selection) == 30L, TRUE))) {
        problem <- c(problem, paste(label, "adaptive replication missing"))
      }
    }
  }
}
if (length(problem)) {
  writeLines(problem)
  stop(length(problem), " benchmark checks remain incomplete", call. = FALSE)
}
cat("Verified all 450 planned dataset/order/split checkpoints.\n")
