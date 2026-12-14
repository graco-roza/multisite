#' Pre-fit compositional and environmental information by zeta order
#'
#' Profiles the finite community under uniform sampling of distinct sites.
#' Relative information divides each response variance by its order-two
#' variance. It can exceed one, rise with order, or be undefined. Exact zeta
#' moments use occupancy counts and sorted relative abundances. McGeoch et al. (2019,
#' doi:10.1002/ecy.2832) established incidence-based zeta variance.
#'
#' Incidence is one minus shared richness divided by mean set richness.
#' Relative abundance is one minus the sum of within-set minima of species
#' proportions. Its occupancy component sums mean proportions for species
#' missing from at least one site. Its heterogeneity component sums mean
#' minus minimum proportions for species occurring at every site. The two
#' components add to relative-abundance dissimilarity. Their variances also
#' depend on their covariance. These are descriptive partitions of the response.
#'
#' Environmental position is a set mean. Linear and nonlinear position
#' variances are computed with the finite-population correction. Spread is
#' the mean pairwise difference, with exact variance from edge inclusion
#' probabilities. Joint rank and conditioning use centred, unit-scaled
#' design columns. Geographic splines use a common distance range across orders.
#' Raw predictor-specific variances and the nonlinear basis variances are
#' returned in the `environment_detail` attribute.
#'
#' The pre-fit flags identify provable degeneracy and otherwise indicate
#' candidates for model checking. They do not establish ecological inference
#' or set a transferable threshold. Use [msgdum_validate_components()] or
#' [msgdum_validate()] to check performance on held-out sites.
#' Numerical standard errors quantify combination integration on fixed sites.
#'
#' @param community Numeric sites by species matrix. Every site must have
#'   a positive finite total for the abundance diagnostics.
#' @param environment Optional numeric sites by predictors data frame or matrix
#'   in community order. Predictors with fewer than four distinct values
#'   are reported as unsupported by the spline design.
#' @param coordinates Optional two-column site coordinates, used with
#'   environmental predictors for the geographic distance term.
#' @param orders Distinct orders from two to the number of sites. For planned
#'   abundance or incidence models, the default checks through the smaller of
#'   maximum species occupancy and the number of sites minus one. Descriptive
#'   calls default to orders two through the smaller of 30 and the site count.
#' @param geographic Include geographic spread in the prospective model.
#' @param pilot_sets Uniform combinations per numerical precision pilot.
#' @param support Central probability for order-specific environmental support.
#' @param tolerance Numerical effect tolerance in logit units.
#' @param level Working simultaneous normal probability.
#' @param safety Safety multiplier for the estimated draw count.
#' @param error Use maximum absolute error or distribution-weighted RMS error.
#' @param memory_gib Available memory in GiB for the minimum-storage check.
#'   The default `Inf` leaves memory unconstrained. Measured peak memory can
#'   exceed the minimum storage, and feasibility does not guarantee allocation.
#' @param response One of `"relative"`, `"incidence"`, `"occupancy"`,
#'   `"heterogeneity"`, or `"all"`.
#' @param method `"auto"` uses analytical moments and enumerates small
#'   populations when other quantities require integration. `"sample"` uses
#'   independent pools for non-analytical quantities. `"exact"` requires
#'   enumeration of quantities without an analytical result, within `exact_limit`.
#' @param combinations Number of IID uniform combinations per numerical pool.
#' @param pools Number of independent numerical pools, at least two.
#' @param exact_limit Maximum number of combinations to enumerate at an order.
#' @param threshold_limit Maximum number of nonzero abundance thresholds for
#'   exact covariance of minimum-abundance indicators. Zero disables that
#'   calculation. Its memory use is quadratic in the retained thresholds.
#' @param seed Optional random seed.
#' @param lonlat Interpret coordinates as longitude and latitude in degrees.
#' @return An order data frame of class `zeta_order_information`. Multiple
#'   responses give one row per response and order with shared ecological and
#'   environmental columns. The `candidate_orders` attribute contains the
#'   pre-fit candidate orders by response. Exact numerical errors are zero.
#'   Sharing bounds and the sharing interval are both reported. For relative or
#'   incidence responses with environmental predictors, [summary()] also gives
#'   order-level planning, maxima for composition, environment and computational
#'   feasibility, and recommended orders. Preparation fits zero regressions.
#'
#' @section Plotting:
#' When environmental predictors and order two are available, `plot()` displays
#' sharing, relative compositional and environmental variance, and design
#' conditioning. Use `type = "diagnostics"` for the detailed panels and
#' `type = "feasibility"` or [plot_order_feasibility()] for the planning plot.
#' @section Assumptions and limitations:
#'   Comparisons share a finite observed pool. Low sharing or a poorly conditioned design can limit modelling at a given order. Candidate flags do not replace site-level validation.
#' @references
#'   McGeoch, M. A. et al. (2019). Measuring continuous compositional change using decline and decay in zeta diversity. *Ecology* 100, e02832. \doi{10.1002/ecy.2832}.
#' @examples
#' x <- cbind(diatom = c(5, 2, 1, 4, 3, 5), green = c(0, 3, 0, 1, 2, 0),
#'            flagellate = c(2, 0, 3, 0, 1, 2))
#' info <- zeta_order_information(x, orders = 2:4)
#' info[c("order", "sharing_probability", "response_variance")]
#' sim <- simulate_metacommunity(12, 20, seed = 12)
#' planned <- zeta_order_information(sim$comm, sim$env, orders = 2:3,
#'                                   pilot_sets = 256, seed = 12)
#' summary(planned)$recommended_orders
#' plot(planned, type = "feasibility")
#' @details
#' Planning applies to additive linear-position MS-GDUM with zero ridge.
#' Compositional variation must exceed twice its numerical standard error and
#' sharing must be observed. Supported-gradient joint Gaussian pilots forecast
#' the number of random combinations. A smaller exact population is used as
#' an enumeration alternative. The plan retains the compositional maximum,
#' including orders whose environmental forecast or storage is unresolved.
#' The diagnostic is a numerical forecast. It does not assess ecology at
#' new sites or guarantee reliability of estimated relationships.
#' @export
zeta_order_information <- function(community, environment = NULL,
    coordinates = NULL, orders = NULL, response = "relative", method = "auto",
    combinations = 1000L, pools = 4L, exact_limit = 5000L, seed = NULL,
    lonlat = FALSE, threshold_limit = 256L,
    geographic = !is.null(coordinates), pilot_sets = 4096L,
    support = .95, tolerance = .05, level = .95, safety = 2,
    error = c("maximum", "rms"), memory_gib = Inf) {
  error <- match.arg(error)
  response <- match.arg(response, c("relative", "incidence", "occupancy", "heterogeneity", "all"))
  if (anyNA(community)) stop("Community values must be finite.")
  community <- .conditional_community(community)
  n <- nrow(community)
  if (n < 2L) stop("At least two sites are required.")
  if (!is.numeric(memory_gib) || length(memory_gib) != 1L || is.na(memory_gib) || memory_gib <= 0)
    stop("memory_gib must be positive.")
  .coverage_flag(geographic, "geographic")
  if (geographic && is.null(coordinates)) stop("Geographic modelling requires coordinates.")
  upper <- min(n - 1L, max(colSums(community > 0)))
  planning_enabled <- !is.null(environment) && response %in% c("relative", "incidence")
  if (planning_enabled) {
    pilot_sets <- .set_design_integer(pilot_sets, "pilot_sets", 2L)
    .coverage_fraction(support, "support")
    .coverage_fraction(level, "level")
    if (support == 1 || level == 1) stop("`support` and `level` must be less than one.")
    .coverage_scalar(tolerance, "tolerance", 0)
    .coverage_scalar(safety, "safety", 0)
  }
  if (is.null(orders)) {
    orders <- if (!planning_enabled) seq.int(2L, min(30L, n)) else seq.int(2L, max(2L, upper))
  }
  if (!length(orders) || anyDuplicated(orders)) stop("Provide distinct orders.")
  orders <- vapply(orders, .zeta_order_integer, integer(1L), n = n, minimum = 2L)
  run <- function() {
    ecological <- .zeta_order_information_base(community = community,
      environment = environment, coordinates = if (geographic) coordinates else NULL,
      orders = orders, response = response, method = method, combinations = combinations,
      pools = pools, exact_limit = exact_limit, seed = NULL, lonlat = lonlat,
      threshold_limit = threshold_limit)
    # Preserve legacy descriptive component and ecology-only calls.
    if (!planning_enabled) return(ecological)
    .zeta_order_information_plan(ecological, community, environment, coordinates,
      orders, response, geographic, lonlat, pilot_sets, support, tolerance,
      level, safety, error, memory_gib)
  }
  if (is.null(seed)) run() else withr::with_seed(seed, run())
}

.zeta_order_information_plan <- function(ecological, community, environment, coordinates,
    orders, response, geographic, lonlat, pilot_sets, support, tolerance,
    level, safety, error, memory_gib) {
  n <- nrow(community)
  upper <- min(n - 1L, max(colSums(community > 0)))
  env <- as.data.frame(environment)
  type <- if (response == "relative") "abundance" else "incidence"
  seeds <- sample.int(.Machine$integer.max, length(orders))
  diagnostics <- setNames(vector("list", length(orders)), as.character(orders))
  results <- vector("list", length(orders))
  for (j in seq_along(orders)) {
    k <- orders[j]
    row <- ecological[ecological$order == k, , drop = FALSE]
    possible <- round(choose(n, k))
    structural_zero <- (is.finite(row$response_variance) && row$response_variance == 0 &&
      row$variance_method != "sampled") || k > upper || possible <= 1
    composition_ok <- isTRUE(is.finite(row$response_variance) && is.finite(row$variance_se) &&
      row$response_variance > 2 * row$variance_se && row$sharing_probability > 0 && possible > 1)
    result <- data.frame(order = k, possible = possible,
      compositional_information = if (structural_zero) FALSE else if (composition_ok) TRUE else NA,
      environmental_information = NA, required_sets = NA_real_, random_forecast = NA_real_,
      exact = FALSE, condition_number = NA_real_, pilot_agreement = NA_real_,
      index_limit = floor(.Machine$integer.max / k), index_feasible = NA,
      minimum_memory_gib = NA_real_, design_storage = NA_character_, memory_feasible = NA,
      feasible = FALSE,
      status = "unresolved", reason = NA_character_)
    if (structural_zero) {
      result$status <- "insufficient_composition"
      result$reason <- "No compositional variation."
    } else if (!composition_ok) {
      result$status <- "unresolved_composition"
      result$reason <- "Compositional variation not resolved by pilot."
    } else if (isTRUE(row$unsupported_predictors > 0)) {
      result$environmental_information <- FALSE
      result$status <- "unsupported_basis"
      result$reason <- "Predictors do not support current spline basis."
    } else {
      info <- tryCatch(msgdum_information(community, env, order = k, type = type,
        coordinates = if (geographic) coordinates else NULL,
        lonlat = lonlat, geographic = geographic, pilot_sets = pilot_sets, tolerance = tolerance, level = level, safety = safety,
        exact_limit = min(pilot_sets, result$index_limit), seed = seeds[j],
        method = "gaussian", target = "supported", support = support, error = error),
        error = function(e) e)
      if (inherits(info, "error")) {
        result$status <- "unresolved_diagnostic"
        result$reason <- conditionMessage(info)
      } else {
        diagnostics[[j]] <- info
        s <- summary(info)
        result$condition_number <- s$condition_number
        result$pilot_agreement <- s$pilot_agreement
        result$random_forecast <- s$extrapolated_sets
        valid <- isTRUE(s$status %in% c("exact", "extrapolated") &&
          is.finite(s$recommended_sets) && s$recommended_sets > 0)
        if (!valid) {
          result$status <- s$status
          result$reason <- if (!is.na(s$detail)) s$detail else "Environmental precision unresolved."
        } else {
          result$environmental_information <- TRUE
          required <- min(s$recommended_sets, possible)
          result$required_sets <- required
          result$exact <- is.finite(possible) && required == possible
          f <- .msgdum_feasibility(k, required, ncol(env), n, geographic, memory_gib)
          result$index_feasible <- f$index_feasible
          result$minimum_memory_gib <- f$minimum_memory_gib
          result$design_storage <- f$design_storage
          result$memory_feasible <- f$memory_feasible
          result$feasible <- f$feasible
          result$status <- if (!f$index_feasible) "computationally_infeasible" else
            if (!f$memory_feasible) "memory_budget_exceeded" else "feasible"
          result$reason <- switch(result$status,
            computationally_infeasible = "Native combination matrix limit exceeded.",
            memory_budget_exceeded = "Minimum storage exceeds memory budget.",
            feasible = if (result$exact) "Complete enumeration recommended." else "Supported-gradient precision forecast available.")
        }
      }
    }
    results[[j]] <- result
  }
  planning <- do.call(rbind, results)
  rownames(planning) <- NULL
  highest <- function(x) if (length(x)) max(x) else NA_integer_
  feasible <- planning$order[planning$feasible %in% TRUE]
  out <- ecological
  for (column in setdiff(names(planning), names(out)))
    out[[column]] <- planning[[column]][match(out$order, planning$order)]
  attr(out, "max_compositional_order") <- highest(planning$order[planning$compositional_information %in% TRUE])
  attr(out, "max_environmental_order") <- highest(planning$order[planning$environmental_information %in% TRUE])
  attr(out, "max_feasible_order") <- highest(feasible)
  attr(out, "feasible_orders") <- feasible
  attr(out, "recommended_orders") <- intersect(unique(c(2L, 3L, highest(feasible))), feasible)
  attr(out, "planning") <- planning
  attr(out, "information_diagnostics") <- diagnostics
  attr(out, "precision_settings") <- list(position = "linear", ridge = 0,
    target = "supported", method = "gaussian", support = support, tolerance = tolerance,
    level = level, safety = safety, error = error, memory_gib = memory_gib, calibrated = FALSE)
  out
}

.msgdum_feasibility <- function(order, n_sets, n_predictors, n_sites,
                                geographic = FALSE, memory_gib = Inf) {
  p <- 1 + 4 * n_predictors + 3 * geographic
  # The exact sampler and the existing coverage/precision interfaces enforce
  # this product limit even though R itself can address long matrix vectors.
  index_limit <- floor(.Machine$integer.max / order)
  index_ok <- is.finite(n_sets) && n_sets > 0 && n_sets <= index_limit
  compact <- .gdum_use_compact_shape(n_sets, n_predictors, n_sites)
  index_bytes <- 4 * n_sets * order
  pair_count <- choose(n_sites, 2L)
  design_bytes <- if (compact) {
    8 * (3 * n_predictors * pair_count + n_predictors * n_sites + geographic * pair_count)
  } else 8 * n_sets * p
  # Prepared response, trial and sampling-weight vectors coexist with the
  # design. These are known payloads, with peak R allocation typically higher.
  minimum_gib <- (index_bytes + design_bytes + 24 * n_sets +
    if (geographic) 8 * as.double(n_sites)^2 else 0) / 1024^3
  memory_ok <- is.finite(minimum_gib) && minimum_gib <= memory_gib
  data.frame(order = order, n_sets = n_sets, design_columns = p,
    index_limit = index_limit, index_feasible = index_ok,
    index_gib = index_bytes / 1024^3, design_gib = design_bytes / 1024^3,
    design_storage = if (compact) "compact" else "dense",
    minimum_memory_gib = minimum_gib, memory_budget = memory_gib,
    memory_feasible = memory_ok, feasible = index_ok && memory_ok)
}

#' @export
summary.zeta_order_information <- function(object, ...) {
  planning <- attr(object, "planning")
  if (is.null(planning)) return(summary(as.data.frame(object), ...))
  list(max_compositional_order = attr(object, "max_compositional_order"),
    max_environmental_order = attr(object, "max_environmental_order"),
    max_feasible_order = attr(object, "max_feasible_order"),
    recommended_orders = attr(object, "recommended_orders"),
    precision_settings = attr(object, "precision_settings"), planning = planning)
}

#' Plot the computational feasibility of candidate zeta orders
#'
#' @param x A planning result from [zeta_order_information()].
#' @returns A ggplot of combination budgets, native index limits and order
#'   statuses. A triangle denotes an order without a resolved budget.
#' @export
plot_order_feasibility <- function(x) {
  d <- attr(x, "planning")
  if (is.null(d)) stop("Environmental planning information is required.")
  d$budget_resolved <- is.finite(d$required_sets) & d$required_sets > 0
  baseline <- min(c(d$index_limit, d$required_sets[d$budget_resolved])) / 10
  d$display_budget <- ifelse(d$budget_resolved, d$required_sets, baseline)
  colours <- setNames(rep("grey60", length(unique(d$status))), unique(d$status))
  colours[c("feasible", "computationally_infeasible", "memory_budget_exceeded")] <-
    c("#438B79", "#B44C43", "#D5AC64")
  ggplot2::ggplot(d, ggplot2::aes(x = .data$order)) +
    ggplot2::geom_line(ggplot2::aes(y = .data$index_limit, linetype = "Native matrix limit"), colour = "grey40") +
    ggplot2::geom_line(ggplot2::aes(y = .data$required_sets), colour = "grey60", na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(y = .data$display_budget, colour = .data$status,
                                    shape = .data$budget_resolved), size = 3) +
    ggplot2::scale_y_log10() +
    ggplot2::scale_colour_manual(values = colours) +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 17, `TRUE` = 16),
                                labels = c(`FALSE` = "Unresolved budget", `TRUE` = "Required budget")) +
    ggplot2::labs(x = "Zeta order", y = "Required combinations", colour = NULL, linetype = NULL, shape = NULL) +
    ggplot2::theme_classic(base_size = 12) + ggplot2::theme(legend.position = "bottom")
}
