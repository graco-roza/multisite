# Rscript profile.R CHECKPOINTS calibration|validation|empirical [community id]
library(multisite)
root <- "docs/adaptive-sampling/information-budget/independent-validation"
source(file.path(root, "design.R"))
source(file.path(root, "common.R"))
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 2:3)
store <- args[1L]
cohort <- args[2L]
previous_store <- Sys.getenv("MULTISITE_ANALYTICAL_CACHE")
if (cohort == "validation") stopifnot(file.exists(file.path(store, "frozen.rds")))
d <- if (cohort == "empirical") readRDS(file.path(store, "empirical-communities.rds")) else
  validation_communities(cohort)
if (length(args) == 3L) d <- d[d$community_id == args[3L], , drop = FALSE]
stopifnot(nrow(d) > 0L)
d <- d[order(d$replicate, d$scenario), , drop = FALSE]
for (i in seq_len(nrow(d))) {
  case <- d[i, ]
  rownames(case) <- NULL
  path <- file.path(store, "profiles", paste0(case$community_id, ".rds"))
  if (file.exists(path)) {
    previous <- readRDS(path)
    rownames(previous$case) <- NULL
    if (!identical(previous$case, case)) stop("The checkpoint does not match the scenario design: ", path)
    next
  }
  p <- checkpoint(path, {
    sim <- load_validation_community(case, store)
    old <- if (nzchar(previous_store)) {
      file <- file.path(previous_store, "profiles", paste0(case$community_id, ".rds"))
      if (file.exists(file)) readRDS(file)
    }
    if (!is.null(old)) {
      rownames(old$case) <- NULL
      if (!identical(old$case, case)) stop("Analytical checkpoint does not match the scenario.")
    }
    elapsed <- system.time(selection <- tryCatch(select_feasible(sim, case$seed + 120000L, old$selection),
      error = function(e) list(profile = NULL, orders = integer(), maximum = NA_integer_,
        error = conditionMessage(e))))[["elapsed"]]
    list(case = case, ecology = ecological_summary(sim$community), selection = selection,
         elapsed = elapsed)
  })
  message(case$community_id, "  orders ", paste(p$selection$orders, collapse = ", "),
          "  max feasible ", p$selection$maximum, "  max compositional ", p$selection$max_compositional_order, "  ", p$elapsed, " s")
}
