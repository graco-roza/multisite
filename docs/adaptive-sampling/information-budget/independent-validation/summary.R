validation_paths <- function(store, dir, cohort) {
  list.files(file.path(store, dir), paste0("^", cohort, "-.*[.]rds$"), full.names = TRUE)
}

role_rows <- function(d) {
  if (is.null(d) || !nrow(d)) return(NULL)
  rbind(cbind(subset(d, order == 2L), role = rep("Order 2", sum(d$order == 2L))),
        cbind(subset(d, order == 3L), role = rep("Order 3", sum(d$order == 3L))),
        cbind(subset(d, order == maximum_order), role = rep("Maximum feasible",
                                                           sum(d$order == d$maximum_order))))
}

validation_summary <- function(store, cohort) {
  profiles <- lapply(validation_paths(store, "profiles", cohort), readRDS)
  results <- lapply(validation_paths(store, "results", cohort), readRDS)
  names(results) <- vapply(results, function(d) d$case$id, character(1L))
  choices <- if (cohort == "calibration") validation_targets() else {
    frozen <- readRDS(file.path(store, "frozen.rds"))
    subset(validation_targets(), key == frozen$key)
  }
  profile_table <- do.call(rbind, lapply(profiles, function(p) attach_case(p$case,
    cbind(p$ecology, maximum_order = p$selection$maximum,
          max_compositional_order = if (length(p$selection$max_compositional_order)) p$selection$max_compositional_order else NA_integer_,
          max_environmental_order = if (length(p$selection$max_environmental_order)) p$selection$max_environmental_order else NA_integer_,
          original_analytical_maximum = if (length(p$selection$original_analytical_maximum)) p$selection$original_analytical_maximum else NA_integer_,
          selection = if (!is.null(p$selection$error)) "diagnostic_error" else if (!length(p$selection$orders)) {
            "no_informative_order"
          } else "feasible", elapsed = p$elapsed))))
  selected <- do.call(rbind, lapply(profiles, function(p) {
    if (length(p$selection$orders)) attach_case(p$case, data.frame(order = p$selection$orders,
      maximum_order = p$selection$maximum,
      max_compositional_order = if (length(p$selection$max_compositional_order)) p$selection$max_compositional_order else NA_integer_,
      original_analytical_maximum = if (length(p$selection$original_analytical_maximum)) p$selection$original_analytical_maximum else NA_integer_))
  }))
  forecast <- do.call(rbind, lapply(results, function(r) attach_case(r$case, r$budgets)))
  if (!is.null(selected)) {
    partial <- do.call(rbind, lapply(seq_len(nrow(selected)), function(i) {
      case <- selected[i, , drop = FALSE]
      case$id <- paste0(case$community_id, "-k", case$order)
      path <- file.path(store, "fits", case$id, "forecast.rds")
      if (!file.exists(path) || case$id %in% names(results)) return(NULL)
      f <- readRDS(path)
      d <- do.call(rbind, Map(function(info, key) {
        s <- info$summary
        s$key <- key
        s$budget <- pmin(s$possible, s$recommended_sets)
        s$sampling <- if (!is.finite(s$budget)) "undetermined" else if (s$budget == s$possible) "exact" else "random"
        s$feasibility <- if (!is.finite(s$budget)) "diagnostic_unresolved" else if (
          s$budget > .Machine$integer.max %/% case$order) "storage_unresolved" else "pending"
        s
      }, f, names(f)))
      attach_case(case, d)
    }))
    forecast <- rbind(forecast, partial)
  }
  all_scores <- do.call(rbind, lapply(results, function(r) attach_case(r$case, r$scores)))
  references <- do.call(rbind, lapply(results, function(r) {
    d <- r$reference
    attach_case(r$case, data.frame(reference_status = d$status, kind = d$kind,
      reference_size = if (!is.null(d$size)) d$size else NA_real_,
      reference_gap = if (!is.null(d$gap)) d$gap else NA_real_,
      reference_seconds = sum(d$history$seconds)))
  }))
  if (is.null(selected)) return(list(profiles = profile_table))
  selected$id <- paste0(selected$community_id, "-k", selected$order)
  selected <- merge(selected, choices, by = NULL)
  keep <- c("id", "key", "budget", "sampling", "feasibility", "runtime_seconds")
  if (is.null(forecast)) forecast <- data.frame(id = character(), key = character(), budget = numeric(),
    sampling = character(), feasibility = character(), runtime_seconds = numeric())
  if (is.null(references)) references <- data.frame(id = character(), reference_status = character())
  selected <- merge(selected, forecast[keep], by = c("id", "key"), all.x = TRUE)
  selected <- merge(selected, references[c("id", "reference_status")], by = "id", all.x = TRUE)
  if (!is.null(all_scores)) {
    if (anyDuplicated(forecast[c("id", "key")])) stop("Duplicate forecasts")
    score <- merge(all_scores, forecast[c("id", "key", "budget")], by = c("id", "key", "budget"))
    groups <- split(score, interaction(score$id, score$key, drop = TRUE))
    summary <- do.call(rbind, lapply(groups, function(d) {
      mean_or_missing <- function(x) if (any(is.finite(x))) mean(x, na.rm = TRUE) else NA_real_
      data.frame(id = d$id[1L], key = d$key[1L], fits = nrow(d), successes = sum(d$pass),
        converged = sum(d$convergence == "converged"), full_recovery = mean(d$full_curve_pass),
        prediction_RMSE = mean_or_missing(d$prediction_RMSE),
        importance_rank_agreement = mean_or_missing(d$importance_rank_agreement),
        position_direction_agreement = mean_or_missing(d$position_direction_agreement))
    }))
    selected <- merge(selected, summary, by = c("id", "key"), all.x = TRUE)
  } else {
    score <- NULL
    selected$fits <- selected$successes <- selected$converged <- NA_integer_
  }
  failed_file <- file.path(store, "condition-logs", "failed-conditions.csv")
  failed <- if (file.exists(failed_file)) read.csv(failed_file, header = FALSE)$V1 else character()
  selected$outcome <- ifelse(is.na(selected$reference_status), "pending", ifelse(
    selected$reference_status != "converged", selected$reference_status, ifelse(
      selected$feasibility != "feasible", selected$feasibility, ifelse(
        is.na(selected$fits), "fit_unresolved", ifelse(selected$sampling == "exact", "exact", "random")))))
  resolved_failure <- selected$feasibility %in% c("storage_unresolved", "diagnostic_unresolved")
  selected$outcome[resolved_failure] <- selected$feasibility[resolved_failure]
  lost <- selected$outcome == "pending" & selected$id %in% failed
  selected$outcome[lost] <- "worker_unresolved"
  list(profiles = profile_table, selected = selected, forecasts = forecast, references = references,
       all_scores = all_scores, score = score, results = results)
}

community_reliability <- function(d, by = c("key", "role")) {
  group <- split(d, do.call(interaction, c(d[by], list(drop = TRUE))))
  do.call(rbind, lapply(group, function(x) {
    random <- subset(x, outcome == "random" & fits == 10L)
    complete <- nrow(random)
    unknown <- sum(!x$outcome %in% c("random", "exact") | (x$outcome == "random" & x$fits != 10L))
    if (complete) {
      proportion <- random$successes / 10
      strata <- split(proportion, random$scenario)
      ci <- if (complete == 1L) c(NA_real_, NA_real_) else withr::with_seed(627L, {
        estimates <- replicate(2000L, mean(unlist(lapply(strata, function(v) v[sample.int(
          length(v), replace = TRUE)]))))
        unname(quantile(estimates, c(.025, .975)))
      })
      rate <- mean(proportion)
    } else {
      rate <- NA_real_
      ci <- c(NA_real_, NA_real_)
    }
    data.frame(x[1L, by, drop = FALSE], random_communities = complete,
      exact_communities = sum(x$outcome == "exact"), unassessed_communities = unknown,
      random_recovery = rate, lower = ci[1L], upper = ci[2L],
      recovery_if_unassessed_fail = if (complete + unknown > 0) sum(random$successes) /
        (10 * (complete + unknown)) else NA_real_,
      median_draws = if (complete) median(random$budget) else NA_real_)
  }))
}
