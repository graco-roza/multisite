# Rscript report.R CHECKPOINTS COHORT OUTPUT
library(multisite)
library(ggplot2)
root <- "docs/adaptive-sampling/information-budget/independent-validation"
source(file.path(root, "design.R"))
source(file.path(root, "common.R"))
source(file.path(root, "summary.R"))
source(file.path(root, "evaluate.R"))
ms <- asNamespace("multisite")
args <- commandArgs(TRUE)
store <- args[1L]
cohort <- args[2L]
output <- args[3L]
dir.create(output, recursive = TRUE, showWarnings = FALSE)
table_file <- function(data, name, compress = FALSE) {
  if (is.null(data)) return(invisible(NULL))
  path <- file.path(output, paste0(name, if (compress) ".csv.gz" else ".csv"))
  if (compress) {
    con <- gzfile(path, "wt", compression = 9)
    on.exit(close(con))
    write.csv(data, con, row.names = FALSE)
  } else write.csv(data, path, row.names = FALSE)
}
a <- validation_summary(store, cohort)
profiles <- lapply(validation_paths(store, "profiles", cohort), readRDS)
table_file(a$profiles, "communities")
planning <- do.call(rbind, lapply(profiles, function(p) {
  d <- p$selection$planning
  if (is.null(d)) return(NULL)
  d$selected <- d$order %in% p$selection$orders
  d$selection_reason <- ifelse(d$selected, "recommended",
    ifelse(d$feasible, "feasible outside the three requested order roles", d$status))
  attach_case(p$case, d)
}))
table_file(planning, "order-planning", compress = TRUE)
if (!is.null(planning)) {
  columns <- c("order", "status", "reason", "selected", "selection_reason")
  off_grid <- do.call(rbind, lapply(profiles, function(p) {
    d <- p$selection$planning
    orders <- setdiff(seq.int(2L, p$case$sites), d$order)
    if (!length(orders)) return(NULL)
    status <- if (is.null(d)) rep("planning_unresolved", length(orders)) else
      ifelse(orders == p$case$sites, "single_population_group", "outside_structural_range")
    reason <- if (is.null(d)) rep("No completed planning table.", length(orders)) else
      ifelse(orders == p$case$sites, "The population contains one group.",
             "No species can be shared at this order.")
    data.frame(order = orders, status = status, reason = reason, selected = FALSE,
               selection_reason = status)
  }))
  counted <- rbind(planning[columns], off_grid)
  counts <- aggregate(rep(1L, nrow(counted)), counted, sum)
  names(counts)[6L] <- "communities"
  counts$total_communities <- ave(counts$communities, counts$order, FUN = sum)
  counts$fraction <- counts$communities / counts$total_communities
  table_file(counts[order(counts$order, counts$status), ], "order-exclusion-counts")
  maxima <- merge(a$profiles, planning[c("community_id", "order", "status", "reason")],
    by.x = c("community_id", "max_compositional_order"), by.y = c("community_id", "order"),
    all.x = TRUE)
  table_file(maxima, "maximum-order-comparison")
}
table_file(do.call(rbind, lapply(profiles, function(p) attach_case(p$case, p$selection$profile))),
           "order-information", compress = TRUE)
table_file(a$selected, "verification-status")
table_file(a$forecasts, "forecasts")
table_file(a$references, "references")
table_file(a$score, "recommended-budget-scores")
table_file(a$all_scores, "all-budget-scores", compress = TRUE)
archive <- function(name) {
  do.call(rbind, lapply(a$results, function(r) attach_case(r$case, r[[name]])))
}
table_file(archive("effects"), "effect-recovery", compress = TRUE)
table_file(archive("importance"), "predictor-importance", compress = TRUE)
table_file(archive("coefficients"), "coefficients", compress = TRUE)
table_file(archive("audit_mass"), "realised-support")
table_file(do.call(rbind, lapply(a$results, function(r) attach_case(r$case, r$reference$history))),
           "reference-history")
rss <- do.call(rbind, lapply(a$results, function(r) {
  file <- file.path(store, "condition-logs", paste0(r$case$id, "-rss.csv"))
  if (file.exists(file)) attach_case(r$case, read.csv(file))
}))
table_file(rss, "sampled-rss")
if (is.null(a$profiles)) quit(save = "no")
theme_set(theme_classic(base_size = 11) + theme(
  legend.position = "bottom", strip.background = element_blank(), strip.text = element_text(face = "bold")
))
save <- function(name, plot, width = 8.5, height = 5) {
  ggsave(file.path(output, paste0(name, ".pdf")), plot, width = width, height = height)
}
colors <- c(full = "#525252", supported = "#438B79", prediction = "#32788E")
save("fig-informative-orders", ggplot(subset(a$profiles, is.finite(maximum_order)),
                                     aes(scenario, maximum_order)) +
  geom_boxplot(width = .45, outlier.shape = NA, colour = "#438B79") +
  geom_point(position = position_jitter(width = .12, height = 0, seed = 120),
             alpha = .5, colour = "#32788E") +
  labs(x = "Simulation scenario", y = "Maximum feasible zeta order",
       caption = "Each point represents an independently simulated community with a feasible order."))
example <- Filter(function(p) {
  d <- p$selection
  length(d$maximum) && length(d$max_compositional_order) &&
    is.finite(d$maximum) && is.finite(d$max_compositional_order) &&
    d$maximum < d$max_compositional_order
}, profiles)
if (length(example)) {
  p <- example[[1L]]
  d <- p$selection
  save("fig-order-feasibility", plot_order_feasibility(d$profile) +
    coord_cartesian(xlim = c(2L, d$max_compositional_order + 2L)) +
    labs(title = p$case$community_id,
         subtitle = paste("Compositional maximum", d$max_compositional_order,
                          "| Feasible maximum", d$maximum)))
}
if (is.null(a$selected)) quit(save = "no")
roles <- role_rows(a$selected)
role_levels <- c("Order 2", "Order 3", "Maximum feasible")
roles$role <- factor(roles$role, role_levels)
reliability <- community_reliability(roles)
per_scenario <- community_reliability(roles, c("scenario", "key", "role"))
table_file(reliability, "reliability-by-order-role")
table_file(per_scenario, "reliability-by-scenario")
d <- subset(roles, is.finite(budget))
if (nrow(d)) {
  save("fig-budgets", ggplot(d, aes(role, budget, colour = target,
                                   shape = sampling)) +
    geom_point(position = position_jitter(width = .12, height = 0, seed = 120), alpha = .6) +
    scale_y_log10(labels = scales::label_comma()) + scale_colour_manual(values = colors) +
    facet_wrap(vars(key), ncol = 3) +
    labs(x = NULL, y = "Recommended combinations", colour = "Target", shape = "Sampling"),
    11, 8)
  save("fig-runtime", ggplot(d, aes(role, runtime_seconds, colour = target)) +
    geom_boxplot(outlier.alpha = .25) + scale_colour_manual(values = colors) +
    labs(x = NULL, y = "Diagnostic elapsed seconds", colour = "Target"))
}
if (!is.null(a$score)) {
  save("fig-scenario-recovery", ggplot(per_scenario, aes(scenario, key, fill = random_recovery)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = ifelse(random_communities > 0, random_communities, "")), size = 3) +
    facet_wrap(vars(role)) +
    scale_fill_gradient(low = "#EBE5EA", high = "#32788E", limits = c(0, 1),
                        na.value = "grey90", labels = scales::label_percent()) +
    labs(x = "Simulation scenario", y = NULL, fill = "Random recovery",
         caption = "Numbers show the independent communities contributing to each estimate."), 11, 6)
}
if (!is.null(a$all_scores)) {
  x <- unique(a$all_scores[c("id", "order", "maximum_order", "budget", "repetition", "exact", "prediction_RMSE")])
  x <- role_rows(subset(x, !exact & is.finite(prediction_RMSE)))
  elapsed <- role_rows(unique(a$all_scores[c("id", "order", "maximum_order", "budget",
                                             "repetition", "exact", "seconds")]))
  if (!is.null(elapsed) && nrow(elapsed)) {
    save("fig-fitting-runtime", ggplot(subset(elapsed, seconds > 0),
        aes(budget, seconds, colour = exact)) + geom_point(alpha = .45) +
        scale_x_log10(labels = scales::label_comma()) + scale_y_log10() +
        scale_colour_manual(values = c(`FALSE` = "#32788E", `TRUE` = "#B7789B"),
                            labels = c("Random", "Exact")) +
        facet_wrap(vars(role), scales = "free_x") +
        labs(x = "Fitted combinations", y = "Fit elapsed seconds", colour = "Sampling"))
  }
  if (!is.null(x) && nrow(x)) {
    save("fig-prediction-error", ggplot(x, aes(budget, prediction_RMSE)) +
      geom_point(colour = "#32788E", alpha = .35) + facet_wrap(vars(role), scales = "free_x") +
      scale_x_log10(labels = scales::label_comma()) +
      labs(x = "Sampled combinations", y = "RMSE versus reference dissimilarity"))
  }
}

# Select a panel by scenario ID and intended budget, without using recovery
# or coefficient estimates to choose which curves to display.
if (!is.null(a$score)) {
  selected <- subset(a$score, !exact & key == "supported-0.95-maximum")
  if (!nrow(selected)) selected <- subset(a$score, !exact)
  if (nrow(selected)) {
    q <- selected[order(selected$order != selected$maximum_order, selected$id, selected$key), ][1L, ]
    r <- a$results[[q$id]]
    p <- r$case
    sim <- if (cohort == "empirical") readRDS(p$data_path) else simulate_validation_community(p)
    geographic <- !is.null(sim$coordinates)
    distance <- if (geographic) coords_dist(as.matrix(sim$coordinates), lonlat = TRUE)
    ev <- withr::with_seed(p$seed + p$order * 12000L + 1000000L,
      ms$uniform_model_sets_cpp(nrow(sim$community), p$order, 8192L))
    d <- msgdum_position_design(msgdum_design(sim$environment, ev, distance,
      dist_range = if (geographic) ms$.pair_distance_range(distance)), sim$environment, "linear")
    info <- readRDS(file.path(store, "fits", q$id, "forecast.rds"))[[q$key]]
    blocks <- if (!is.null(info$support) && nrow(info$support)) {
      validation_auc_curves(d, sim$environment, distance, info$support, "maximum", ms)
    } else {
      lapply(ms$.information_contrasts(d, 101L)$blocks, function(z) {
        list(B = z$C[, z$columns, drop = FALSE], columns = z$columns,
             effect = z$grid$effect[1L], predictor = z$grid$predictor[1L], grid = z$grid$gradient)
      })
    }
    coefficients <- subset(r$coefficients, budget == q$budget)
    if (nrow(coefficients)) {
      arranged <- split(coefficients, coefficients$repetition)
      lines <- do.call(rbind, lapply(blocks, function(z) {
        re <- r$reference$coefficients
        draws <- c(list("Reference" = re), lapply(arranged, function(f) {
          unname(f$value[match(names(re), f$coefficient)])
        }))
        do.call(rbind, Map(function(b, name) data.frame(predictor = z$predictor, effect = z$effect,
          x = z$grid, value = drop(z$B %*% b[z$columns]), line = name,
          type = if (name == "Reference") "Reference" else "Random fit"),
          draws, names(draws)))
      }))
      caption <- paste(q$scenario, "community", q$replicate, "| order", q$order,
                       "| budget", format(q$budget, big.mark = ","), "|", q$key)
      save("fig-response-curves", ggplot(lines, aes(x, value, group = line, colour = type)) +
        geom_line(data = subset(lines, type == "Random fit"), alpha = .6, linewidth = .65) +
        geom_line(data = subset(lines, type == "Reference"), linewidth = 1.05) +
        facet_wrap(vars(effect, predictor), scales = "free", ncol = 4) +
        scale_colour_manual(values = c("Random fit" = "#5083B1", Reference = "#252525")) +
        labs(x = "Environmental gradient or group spread", y = "Anchored contribution (logits)",
             colour = NULL, caption = caption), 11, 6)
      table_file(lines, "curve-figure-data", compress = TRUE)
      imp <- subset(r$importance, budget == q$budget)
      save("fig-predictor-importance", ggplot(imp, aes(predictor, fitted_share)) +
        geom_boxplot(width = .45, outlier.shape = NA, colour = "#32788E") +
        geom_point(position = position_jitter(width = .08, seed = 120),
                   alpha = .45, colour = "#32788E") +
        geom_point(aes(y = reference_share), shape = 23, fill = "white", size = 3) +
        scale_y_continuous(labels = scales::label_percent()) +
        labs(x = NULL, y = "Share of contribution variability",
             caption = paste(caption, "| Open diamonds show the reference.")))
    }
  }
}

message(nrow(a$profiles), " profiled communities, ", length(a$results), " completed fit conditions.")
