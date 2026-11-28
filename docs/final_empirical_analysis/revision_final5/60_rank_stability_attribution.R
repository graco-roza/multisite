# 60_rank_stability_attribution.R: Figure 5 predictor-attribution audit and ranking stability (no refitting).
# (1) consistency: every fit has the same predictor groups, exact enumeration (mc_se = 0) and Shapley efficiency (sum of allocations = held-out D2);
# (2) split-to-split stability of predictor rankings: Spearman of each split's ranking with the median allocation, mean pairwise Spearman, share of splits in which each predictor is top, spread-vs-position agreement.
# Usage (final/): Rscript revision_final5/60_rank_stability_attribution.R <in_dir> <out_prefix>     (random splits: revision_random/tables rv5m ; spatial folds: revision_final5/tables)
suppressMessages({library(dplyr); library(tidyr)}); a <- commandArgs(TRUE); IN <- if (length(a)) a[1] else "revision_random/tables"; OUT <- if (length(a) > 1) a[2] else "revision_final5/tables/random"
sp <- function(x, y) { ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]; if (length(x) < 3 || sd(x) == 0 || sd(y) == 0) NA_real_ else suppressWarnings(cor(x, y, method = "spearman")) }
res_all <- list(); aud <- list()
for (pool in c("shared", "full")) { f <- file.path(IN, sprintf("rv5m_importance_splits_%s.csv", pool)); if (!file.exists(f)) next; I <- read.csv(f, stringsAsFactors = FALSE); I$pool <- pool
  # (1) consistency audit per fit
  au <- I |> group_by(community, order, response, model, split) |> summarise(n_groups = n_distinct(predictor), n_cells = n(), max_mc_se = max(mc_se, na.rm = TRUE), sum_alloc = sum(absolute), D2 = first(D2_heldout), any_na = any(is.na(absolute)), .groups = "drop") |> mutate(efficiency_gap = sum_alloc - D2, pool = pool); aud[[pool]] <- au
  # (2) stability
  P <- I |> filter(!is.na(absolute)) |> group_by(community, order, response, model, split, predictor) |> summarise(abs = sum(absolute), .groups = "drop")
  S <- P |> group_by(community, order, response, model) |> group_modify(~ { w <- pivot_wider(.x, names_from = predictor, values_from = abs); M <- as.matrix(w[, -(1:1)]); med <- apply(M, 2, median); top <- colnames(M)[apply(M, 1, which.max)]
    pr <- if (nrow(M) > 1) combn(nrow(M), 2) else NULL; tab <- table(factor(top, colnames(M))) / nrow(M)
    data.frame(n_splits = nrow(M), median_ranking = paste(names(sort(med, decreasing = TRUE)), collapse = " > "), mean_spearman_to_median = mean(apply(M, 1, sp, y = med), na.rm = TRUE), mean_pairwise_spearman = if (is.null(pr)) NA_real_ else mean(apply(pr, 2, function(i) sp(M[i[1], ], M[i[2], ])), na.rm = TRUE), top_predictor_modal = names(which.max(tab)), top_predictor_modal_share = max(tab), top_shares = paste(sprintf("%s=%.2f", names(tab), tab), collapse = "; ")) }) |> ungroup() |> mutate(pool = pool)
  TP <- I |> filter(predictor == "TP", !is.na(absolute)) |> select(community, order, response, model, split, component, absolute) |> pivot_wider(names_from = component, values_from = absolute) |> group_by(community, order, response, model) |> summarise(n_splits = n(), tp_spread_gt_position_share = mean(spread > position), .groups = "drop") |> mutate(pool = pool)
  res_all[[pool]] <- left_join(S, TP, by = c("community", "order", "response", "model", "pool", "n_splits")) }
dir.create(dirname(OUT), FALSE, TRUE); write.csv(bind_rows(aud), paste0(OUT, "_attribution_audit_by_fit.csv"), row.names = FALSE); R <- bind_rows(res_all); write.csv(R, paste0(OUT, "_ranking_stability.csv"), row.names = FALSE)
A <- bind_rows(aud); cat("fits", nrow(A), "| groups per fit:", paste(unique(A$n_groups), collapse = ","), "| cells per fit:", paste(unique(A$n_cells), collapse = ","), "| max mc_se", max(A$max_mc_se), "| max |efficiency gap|", max(abs(A$efficiency_gap), na.rm = TRUE), "| fits with NA allocations", sum(A$any_na), "\n")
options(width = 200, digits = 3); print(as.data.frame(R |> filter(pool == "shared", model == "linear_const") |> select(community, order, response, mean_spearman_to_median, mean_pairwise_spearman, top_predictor_modal, top_predictor_modal_share)))
