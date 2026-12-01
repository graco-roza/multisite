# Shared runner for the all-pairs benchmarks: all pairs of dates in one model (the lag is a covariate), the exact decomposition, the environmental model, contributions and compensation,
# and the observed values against the date-permutation and stationary-sampling nulls.
suppressMessages({library(data.table); pkgload::load_all(".", quiet = TRUE)})
all_lags <- function(comm, time = "time", metacommunity = NULL) {
  g <- if (is.null(metacommunity)) rep("all", nrow(comm)) else if (is.character(metacommunity) && length(metacommunity) == 1L && metacommunity %in% names(comm)) comm[[metacommunity]] else metacommunity[as.character(comm$site)]
  sort(unique(round(unlist(lapply(split(comm[[time]], g), function(t) { u <- sort(unique(t)); if (length(u) < 2) numeric() else as.vector(stats::dist(u)) })), 8)))
}
run_all_pairs <- function(tag, comm, pred, space, space.type = "lonlat", time = "year", formula = ~ ., metacommunity = NULL, budget = Inf, B = 100L, Bmodel = 0L, cores = 4L, out, seed = 1L, metric = "incidence", curves = TRUE) {
  dir.create(file.path(out, "figures"), showWarnings = FALSE, recursive = TRUE); w <- function(x, f) if (!is.null(x)) data.table::fwrite(x, file.path(out, paste0(f, "_", tag, ".csv")))
  lags <- all_lags(comm, time, metacommunity); cat("\n######", tag, "| lags:", length(lags), "(", min(lags), "to", max(lags), ")\n")
  tr <- st_transitions(comm, pred, space = space, space.type = space.type, time = time, metacommunity = metacommunity, interval = lags, q = 2, budget = budget, metric = metric, seed = seed)
  dec <- st_decompose(tr); cat(nrow(tr$a), "combinations,", length(unique(tr$rows$period)), "contrasts,", length(unique(tr$rows$metacommunity)), "metacommunities\n"); top <- if (!is.null(dec$overall)) dec$overall else dec$metacommunity; print(top[, c("H", "F", "N", "A", "C")])
  m <- tryCatch(suppressWarnings(st_change_model(formula, tr)), error = function(e) { message(tag, " model: ", conditionMessage(e)); NULL }); ct <- NULL; resp <- NULL
  if (!is.null(m)) { print(m$deviance[, c("component", "D2_full", "D2_nuisance", "D2_env")]); print(m$derived); ct <- tryCatch(st_contributions(m), error = function(e) NULL); if (!is.null(ct)) print(ct); if (curves) resp <- tryCatch(st_response(m), error = function(e) NULL) }
  w(dec$contrasts, "decomposition_contrasts"); w(dec$metacommunity, "decomposition_metacommunities"); w(dec$overall, "decomposition_overall")
  if (!is.null(m)) { w(m$coefficients, "model_coefficients"); w(m$deviance, "deviance_explained"); w(m$derived, "derived_R2"); w(m$diagnostics, "model_diagnostics") }
  if (!is.null(ct)) { w(ct$by_overall, "contributions_overall"); w(ct$by_metacommunity, "contributions_metacommunity"); w(ct$compensation, "compensation"); w(ct$pairs, "compensation_pairs"); w(ct$diagnostics, "contribution_diagnostics") }
  if (!is.null(resp)) { w(resp$contrasts, "response_contrasts"); w(resp$status, "response_status") }
  nul <- list(); for (ty in c("permute_dates", "stationary")) { nu <- st_null(tr, ty, B = B, seed = seed, cores = cores); nul[[ty]] <- nu; cat("\n--", ty, "null\n"); print(nu$envelope[!grepl("\\[", nu$envelope$quantity), ]); w(nu$envelope, paste0("null_envelope_", ty)); png(file.path(out, "figures", paste0("null_", ty, "_", tag, ".png")), 2400, 700, res = 200); plot(nu); dev.off() }
  if (Bmodel > 0 && !is.null(m)) { nm <- st_null(tr, "permute_dates", B = Bmodel, formula = formula, seed = seed, cores = cores); cat("\n-- permute_dates null with the environmental model (", Bmodel, "draws)\n"); print(nm$envelope[nm$envelope$quantity %in% c("D2_env", "R2_env_A", "G_env", "prop_cancel", "G_env_share_of_A"), ]); w(nm$envelope, "null_envelope_permute_dates_model") }
  png(file.path(out, "figures", paste0("fig1_trajectory_", tag, ".png")), 1800, 700, res = 200); plot(dec, time = "initial"); dev.off()
  if (!is.null(m)) { png(file.path(out, "figures", paste0("fig6_performance_", tag, ".png")), 1800, 700, res = 200); plot(m); dev.off() }
  if (!is.null(ct)) { png(file.path(out, "figures", paste0("fig34_contributions_", tag, ".png")), 2400, 1100, res = 200); plot(ct); dev.off() }
  invisible(list(tr = tr, dec = dec, model = m, ct = ct, null = nul))
}
