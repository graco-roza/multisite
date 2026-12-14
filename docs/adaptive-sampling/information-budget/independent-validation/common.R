checkpoint <- function(path, value) {
  if (file.exists(path)) return(readRDS(path))
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  result <- force(value)
  tmp <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(tmp))
  saveRDS(result, tmp)
  stopifnot(file.rename(tmp, path))
  result
}

attach_case <- function(case, data) {
  if (is.null(data) || !nrow(data)) return(NULL)
  head <- case[rep(1L, nrow(data)), , drop = FALSE]
  rownames(head) <- NULL
  cbind(head, data[setdiff(names(data), names(head))])
}

select_informative <- function(sim, seed) {
  n <- nrow(sim$community)
  # Above maximum occupancy there is no shared species in any combination.
  # At order n there is one group and no between-group variation.
  limit <- min(n - 1L, max(colSums(sim$community > 0)))
  if (limit < 2L) return(list(profile = NULL, orders = integer(), maximum = NA_integer_))
  p <- zeta_order_information(sim$community, sim$environment, coordinates = sim$coordinates,
    orders = seq.int(2L, limit), response = if (sim$type == "incidence") "incidence" else "relative",
    combinations = 512L, pools = 4L, threshold_limit = 0L,
    lonlat = !is.null(sim$coordinates), seed = seed)
  # The candidate flag rules out provable degeneracy. Require numerical
  # evidence of response variation and a full-rank sampled design as well.
  p$informative <- with(p, candidate & recommended_status == "candidate" &
    sharing_probability > 0 & response_variance > 2 * variance_se &
    design_rank == design_columns & is.finite(design_condition))
  eligible <- p$order[which(p$informative)]
  maximum <- if (length(eligible)) max(eligible) else NA_integer_
  list(profile = p, orders = sort(intersect(c(2L, 3L, maximum), eligible)), maximum = maximum)
}

validation_targets <- function() {
  support <- expand.grid(support = c(.90, .95, .99), error = c("maximum", "rms"))
  support$target <- "supported"
  d <- rbind(data.frame(support = NA_real_, error = "maximum", target = c("full", "prediction")),
             support)
  d$key <- ifelse(is.na(d$support), d$target, paste(d$target, d$support, d$error, sep = "-"))
  d
}

load_validation_community <- function(case, store) {
  if (case$cohort == "empirical") return(readRDS(case$data_path))
  path <- file.path(store, "simulation-data", paste0(case$community_id, ".rds"))
  if (!file.exists(path)) {
    invisible(checkpoint(path, list(seed = case$seed, case = case,
                                    data = simulate_validation_community(case))))
  }
  data <- readRDS(path)
  rownames(data$case) <- rownames(case) <- NULL
  stopifnot(identical(data$case, case))
  data$data
}
