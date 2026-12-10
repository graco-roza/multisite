#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
paths <- list.files(args[1L], "^[a-z]+-k[0-9]+-s[0-9]+[.]rds$", recursive = TRUE, full.names = TRUE)
standard <- c("epa", "southwest", "dune", "ausplots")
paths <- paths[basename(dirname(paths)) %in% standard]
out <- args[[2L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
if (!length(paths)) stop("No completed splits")
bind <- function(items) do.call(rbind, Filter(Negate(is.null), items))
annotate <- function(items, meta) bind(lapply(names(items), function(model) cbind(meta, model, items[[model]])))
extract <- function(path) {
  x <- readRDS(path)
  meta <- unique(x$scores[c("dataset", "order", "split")])
  rownames(meta) <- NULL
  if (nrow(meta) != 1L) stop("No usable scores in ", path)
  d <- x$predictions
  stopifnot(!length(intersect(x$partitions$train, x$partitions$validation)),
            all(x$inner_sites$training %in% x$partitions$train),
            all(x$inner_sites$validation %in% x$partitions$train))
  for (component in unique(d$component)) {
    quantities <- split(d[d$component == component, ], d$model[d$component == component])
    reference <- quantities[[1L]]
    stopifnot(all(vapply(quantities, function(z) identical(z$observed, reference$observed) &&
      identical(z$row, reference$row), TRUE)))
  }
  panels <- split(d, list(model = d$model, component = d$component), drop = TRUE)
  density <- bind(lapply(panels, function(z) {
    bins <- 50L
    ix <- pmin(bins, floor(bins * z$observed) + 1L)
    iy <- pmin(bins, floor(bins * z$predicted) + 1L)
    counts <- table(ix, iy)
    f <- as.data.frame(counts, stringsAsFactors = FALSE)
    f <- f[f$Freq > 0, ]
    data.frame(meta, model = z$model[1L], component = z$component[1L],
      observed = (as.numeric(f$ix) - .5) / bins, predicted = (as.numeric(f$iy) - .5) / bins,
      mass = f$Freq / nrow(z))
  }))
  calibration <- bind(lapply(panels, function(z) {
    breaks <- unique(stats::quantile(z$predicted, seq(0, 1, length.out = 11L)))
    bin <- if (length(breaks) > 1L) cut(z$predicted, breaks, include.lowest = TRUE, labels = FALSE) else 1L
    bins <- aggregate(z[c("observed", "predicted")], list(bin = rep_len(bin, nrow(z))), mean)
    data.frame(meta, model = z$model[1L], component = z$component[1L], bins)
  }))
  coverage <- bind(lapply(names(x$coverage), function(p) {
    z <- x$coverage[[p]]
    source <- if (is.null(z$budget_source)) {
      if (meta$order == 2L) "exact_pairs" else "adaptive"
    } else z$budget_source
    optional <- function(field) if (is.null(z[[field]])) NA else z[[field]]
    cols <- c("combinations", "possible", "coverage", "audit_coverage", "fresh_audit",
      "site_coverage", "design_rank", "design_columns", "design_condition", "converged",
      "exact", "termination", "mean_budget", "median_budget", "lower_budget",
      "upper_budget", "sd_budget", "convergence_rate", "cap_rate", "audit_failure_rate", "repeats")
    for (field in setdiff(cols, names(z$summary))) z$summary[[field]] <- NA
    cbind(meta, partition = p, seconds = x$sampling_time[[p]], budget_source = source,
          pilot_split = optional("pilot_split"), pilot_budget = optional("pilot_budget"),
          pilot_rejected_audit = optional("pilot_rejected_audit"),
          pilot_rejected_site_coverage = optional("pilot_rejected_site_coverage"), z$summary[cols])
  }))
  history <- bind(lapply(names(x$coverage), function(p) {
    z <- x$coverage[[p]]$accumulation
    if (NROW(z)) cbind(meta[c("dataset", "split")], partition = p, z)
  }))
  selection <- bind(lapply(names(x$coverage), function(p) {
    z <- x$coverage[[p]]$selection
    if (NROW(z)) cbind(meta[c("dataset", "split")], partition = p, z)
  }))
  failed <- if (length(x$failures)) cbind(meta, model = names(x$failures), error = unlist(x$failures))
  list(scores = x$scores, density = density, calibration = calibration, coverage = coverage,
       history = history, selected = selection, failures = failed,
       hashes = cbind(meta, training_hash = x$set_hash[["train"]],
                     validation_hash = x$set_hash[["validation"]], seconds = x$elapsed),
       importance = annotate(x$importance, meta), curves = annotate(x$response_curves, meta))
}

files <- lapply(paths, extract)
get <- function(name) bind(lapply(files, `[[`, name))
metrics <- get("scores")
coverage <- get("coverage")
histories <- get("history")
density <- get("density")
calibration <- get("calibration")
importance <- get("importance")
curves <- get("curves")
write <- function(x, name) if (!is.null(x)) utils::write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)
write(metrics, "fold-scores")
write(coverage, "environmental-audits")
write(histories, "coverage-accumulation")
write(get("selected"), "individual-adaptive-selections")
write(get("failures"), "model-errors")
write(get("hashes"), "combination-hashes-and-runtime")
write(calibration, "calibration-bins")
write(importance, "first-split-importance")
write(curves, "first-split-environmental-curves")

metric_names <- c("in_sample_D2", "D2", "R2", "RMSE", "pearson", "spearman", "variance_ratio",
                  "calibration_slope", "calibration_intercept", "bias")
med <- function(x) if (all(!is.finite(x))) NA_real_ else stats::median(x[is.finite(x)])
keys <- c("dataset", "order", "model", "component")
by_keys <- split(metrics, metrics[keys], drop = TRUE)
stats <- bind(lapply(by_keys, function(x) cbind(x[1L, keys], available_splits = nrow(x),
  n_converged = sum(x$converged %in% TRUE), n_convergence_reported = sum(!is.na(x$converged)),
  as.data.frame(lapply(x[metric_names], med)))))
write(stats, "median-scores")
matching <- c("dataset", "order", "split", "component")
reference <- metrics[metrics$model == "MS-GDUM" & metrics$component == "total", c(matching, "D2")]
names(reference)[ncol(reference)] <- "msgdum_D2"
paired <- merge(metrics[metrics$model != "MS-GDUM", c(matching, "model", "D2")],
                reference, by = matching)
paired$delta_D2 <- paired$D2 - paired$msgdum_D2
write(paired, "paired-fold-differences")
write(bind(lapply(split(paired, paired[c("dataset", "order", "model")], drop = TRUE), function(x) {
  finite <- is.finite(x$delta_D2)
  cbind(x[1L, c("dataset", "order", "model")], matched_splits = sum(finite),
        median_delta_D2 = med(x$delta_D2),
        median_absolute_delta_D2 = med(abs(x$delta_D2)),
        fraction_better = if (any(finite)) mean(x$delta_D2[finite] > 0) else NA_real_)
})), "paired-model-contrasts")
main <- c("GDM", "MS-GDM", "MS-GDUM", "Random forest", "Boosted trees")
colours <- c(GDM = "#625981", "MS-GDM" = "#A46731", "MS-GDUM" = "#164B38",
             "Random forest" = "#377F8C", "Boosted trees" = "#3472AA")
performance <- metrics[metrics$component == "total" & metrics$model %in% main, ]
d2 <- ggplot(performance, aes(factor(order), D2, colour = model, fill = model)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55") +
  geom_boxplot(outlier.size = .75, alpha = .18) +
  facet_wrap(~dataset, scales = "free_y") +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = .1),
    breaks = c(-1000, -200, -50, -10, -2, -.5, 0, .25, .75)) +
  scale_colour_manual(values = colours) + scale_fill_manual(values = colours, guide = "none") +
  labs(x = "Zeta order", y = "Cross-validated explained deviance", colour = NULL,
       caption = "Signed pseudo-log axis keeps the full range of negative scores visible.")

save_plot <- function(plot, name, width, height) {
  plot <- plot + theme_classic(base_size = 11) + theme(legend.position = "bottom",
    strip.background = element_blank(), strip.text = element_text(face = "bold", colour = "#164B38"),
    panel.spacing = unit(.65, "lines"))
  ggsave(file.path(out, paste0(name, ".png")), plot, width = width, height = height, dpi = 170)
  ggsave(file.path(out, paste0(name, ".pdf")), plot, width = width, height = height, device = cairo_pdf)
}

save_plot(d2, "01-predictive-performance", 10, 5.5)
for (name in unique(metrics$dataset)) {
  fit <- density[density$dataset == name & density$component == "total" & density$model %in% main, ]
  fit <- aggregate(mass ~ order + model + observed + predicted, fit, sum)
  blocks <- performance[performance$dataset == name, ]
  denominator <- aggregate(split ~ order + model, blocks, function(z) length(unique(z)))
  fit <- merge(fit, denominator, by = c("order", "model"))
  fit$mass <- fit$mass / fit$split
  observed_predicted <- ggplot(fit, aes(observed, predicted, fill = mass)) +
    geom_tile(width = .02, height = .02) +
    geom_abline(colour = "grey55", linetype = "dashed", linewidth = .35) +
    facet_grid(order ~ model, labeller = label_both) +
    coord_fixed(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    scale_x_continuous(breaks = c(0, .5, 1), labels = scales::label_percent()) +
    scale_y_continuous(breaks = c(0, .5, 1), labels = scales::label_percent()) +
    scale_fill_gradient(low = "#e7f2eb", high = "#164B38", trans = "sqrt") +
    labs(x = "Observed dissimilarity", y = "Predicted dissimilarity", fill = "Relative frequency")
  save_plot(observed_predicted, paste0("02-observed-predicted-", name), 11, 2.4 * length(unique(fit$order)))

  cal <- calibration[calibration$dataset == name & calibration$component == "total" &
                       calibration$model %in% main, ]
  midpoint <- aggregate(cbind(observed, predicted) ~ order + model + bin, cal, median)
  reliability <- ggplot(cal, aes(predicted, observed, colour = model)) +
    geom_abline(colour = "grey55", linetype = "dashed", linewidth = .35) +
    geom_line(aes(group = interaction(model, split)), alpha = .12) +
    geom_line(data = midpoint, linewidth = .75) +
    facet_wrap(~order, labeller = label_both) +
    coord_fixed(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    scale_colour_manual(values = colours) + labs(x = "Mean prediction", y = "Mean observation", colour = NULL)
  save_plot(reliability, paste0("03-calibration-", name), 10, 5.5)

  h <- histories[histories$dataset == name & histories$metric == "coverage" & histories$split == 1L, ]
  series <- interaction(h$order, h$partition)
  growing <- h[series %in% names(which(table(series) > 1L)), ]
  cover <- ggplot(h, aes(n_sets, mean, colour = factor(order), fill = factor(order))) +
    geom_hline(yintercept = .95, colour = "grey55", linetype = "dashed") +
    geom_ribbon(data = growing, aes(ymin = lower, ymax = upper), colour = NA, alpha = .17) +
    geom_line(data = growing) + geom_point(size = 1.5) + facet_wrap(~partition) +
    scale_x_log10(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
    scale_y_continuous(labels = scales::label_percent()) +
    labs(x = "Sampled combinations (log scale)", y = "Environmental coverage", colour = "Order", fill = "Order",
         caption = "First split. Ribbons show central 95% replicate intervals.")
  save_plot(cover, paste0("04-coverage-", name), 8, 4)

  imp <- importance[importance$dataset == name & importance$model == "MS-GDUM", ]
  if (nrow(imp)) {
    imp <- do.call(rbind, lapply(split(imp, imp$order), function(z) head(z[order(abs(z$delta_mse),
                                                                              decreasing = TRUE), ], 8L)))
    importance_plot <- ggplot(imp, aes(delta_mse, reorder(feature, delta_mse))) +
      geom_vline(xintercept = 0, colour = "grey55", linewidth = .35) +
      geom_col(fill = "#226866") + facet_wrap(~order, labeller = label_both, scales = "free_y") +
      labs(x = "Increase in validation MSE after permutation", y = NULL,
           caption = "MS-GDUM in the first split. Predictor contributions are permuted jointly across position and spread.")
    save_plot(importance_plot, paste0("05-importance-", name), 9, 5.5)
    features <- unique(imp$feature[imp$order == min(imp$order)])[seq_len(min(4L, sum(imp$order == min(imp$order))))]
    cu <- curves[curves$dataset == name & curves$model %in% main & curves$order == min(imp$order) &
                   sub("[.](position|spread)$", "", curves$feature) %in% features, ]
    curve <- ggplot(cu, aes(gradient, prediction, colour = model)) +
      geom_line() + geom_point(size = .8) + facet_wrap(~feature, scales = "free") +
      scale_colour_manual(values = colours) + labs(x = "Observed environmental gradient (analysis scale)",
        y = "Mean predicted dissimilarity", colour = NULL,
        caption = "First split at the lowest order. Curves average predictions over the observed joint support.")
    save_plot(curve, paste0("05-responses-", name), 10, 7)
  }
  comp <- density[density$dataset == name & density$component %in% c("occupancy", "heterogeneity") &
                    density$model == "Coherent MS-GDUM", ]
  if (nrow(comp)) {
    comp <- aggregate(mass ~ order + component + observed + predicted, comp, sum)
    counts <- metrics[metrics$dataset == name & metrics$model == "Coherent MS-GDUM", ]
    denom <- aggregate(split ~ order + component, counts, function(z) length(unique(z)))
    comp <- merge(comp, denom, by = c("order", "component"))
    comp$mass <- comp$mass / comp$split
    p <- ggplot(comp, aes(observed, predicted, fill = mass)) +
      geom_tile(width = .02, height = .02) + geom_abline(colour = "grey55", linetype = "dashed") +
      facet_grid(order ~ component, labeller = label_both) + coord_fixed(xlim = c(0, 1), ylim = c(0, 1)) +
      scale_fill_gradient(low = "#e7f2eb", high = "#164B38", trans = "sqrt") +
      labs(x = "Observed dissimilarity", y = "Predicted dissimilarity", fill = "Relative frequency")
    save_plot(p, paste0("06-components-", name), 7, 2.5 * length(unique(comp$order)))
  }
}
