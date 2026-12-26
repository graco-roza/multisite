#' How many site combinations to use when fitting a multisite model
#'
#' Profiles compositional information across zeta orders and finds, for each
#' informative order, the sampling method and number of site combinations to use
#' when fitting a model such as [msgdum()]. The diagnostic itself fits no
#' regression. Zeta diversity has an exact solution and needs no sampling
#' (see [zeta_diversity()]).
#'
#' @details
#' The population at order `k` is every set of `k` distinct sites, each equally
#' likely. The table returned for each evaluated order keeps the analytical
#' compositional and environmental moments. [summary()] adds the sampling plan.
#'
#' **Informative orders.** Species occupancies show exactly whether a species
#' can be shared at an order, so an absence of shared species in a small sample
#' is never read as structural absence. An order is `"informative"` when the
#' variance of a requested response, relative to its pairwise variance, is
#' above `min_information` beyond numerical error, `"negligible"` when it is
#' below, `"absent"` when variation is structurally impossible, and
#' `"unresolved"` otherwise.
#'
#' **Orders worth modelling.** Any remaining variation can be described, but a
#' model needs more. An order is recommended for modelling while at least
#' `min_sharing` of its combinations share a species, and the sites can form at
#' least `min_groups` combinations without a site in common (sites divided by
#' order). The second condition is not applied to pairs. Neither uses the
#' environment or fits a model, so they do not show whether predictors matter.
#' The defaults come from simulated communities of 80 to 300 sites, where models
#' fitted to half of the sites predicted the others. Orders counted as useful
#' when predictions kept at least half of the best correlation of that
#' community and were positive in every split. The defaults kept 91 to 93% of
#' useful orders and rejected 89 to 93% of the others. Minimum sharing did
#' nearly all of this. `min_groups` matters when species are widespread, and is
#' less well tested. In the Barro Colorado quadrats spatial
#' predictions faded at lower orders than either limit.
#'
#' **Representative sampling.** A sample is accepted when simultaneous error
#' bounds satisfy all of these criteria.
#' * Means and standard deviations of shared richness, of the requested
#'   dissimilarities, and of environmental position, environmental spread and
#'   geographic spread are within `tolerance`, in population standard
#'   deviations. Joint moments of response with position and spread use the
#'   same limit.
#' * Restricted, intermediate and widespread species, which each supply about
#'   a third of expected sharing, contribute within `tolerance` of their exact
#'   share of expected shared richness.
#' * Every marginal distribution, and random projections of the joint
#'   distribution of composition and environment, are within
#'   `distribution_tolerance` in cumulative probability.
#' * Enough effective draws fall in each supported joint cell of response and
#'   environment, and among combinations that share a species. Conditions
#'   that are nearly absent from the population are not required.
#'
#' Where an exact value exists, the observed error must also meet the limit.
#' Exact values are used for mean shared richness and its variance, mean
#' relative-abundance dissimilarity and both its components, species
#' contributions, squared species minima, and the mean and variance of position
#' and spread. The remaining quantities use Monte Carlo error.
#'
#' **Combinations for models.** The smallest representative sample describes the
#' population, but a model with many coefficients or a weak signal needs more.
#' [msgdum_combinations()] gives the number at which the predictions of a model
#' that explains `min_r2` of the variation agree with those of the model fitted
#' to all combinations. The recommendation is the larger of the two numbers, or
#' every combination when fewer exist. Individual curves, the ranking of
#' similarly important predictors and narrow intervals can need more. Check a
#' fitted model with [msgdum_precision()].
#'
#' **Stopping.** Draws accumulate until every criterion is met. The error
#' probability at check `j` is `(1 - level) / (j (j + 1))`, shared across
#' all quantities, so repeated checking does not inflate the chance of
#' accepting an inadequate sample. Bounds are asymptotic, with a
#' distribution-free (Dvoretzky-Kiefer-Wolfowitz) constant for distributions.
#'
#' **Sampling methods.** An independent pool forecasts the draws needed by
#' uniform and species-informed sampling. The species-informed sampler mixes
#' uniform draws with draws that share a species and is always evaluated with
#' its importance weights, which cannot exceed two. Environmentally
#' stratified draws are marginally uniform, and a pilot measures whether they
#' reduce variance. The method needing the fewest combinations is then checked
#' on its own draws. Complete enumeration is recommended when the population is
#' no larger than that budget.
#'
#' @param community Numeric sites by species matrix. Every site must have
#'   a positive finite total.
#' @param environment Optional numeric sites by predictors data frame or matrix
#'   in community order.
#' @param coordinates Optional two-column site coordinates, used with
#'   environmental predictors for geographic spread.
#' @param order Distinct orders from two to the number of sites. By default,
#'   orders run to the largest at which any species can still be shared and
#'   combinations can differ. With more than 30 such orders, a grid is
#'   evaluated and then refined around the largest representative order.
#' @param type `"abundance"` (relative abundance, with its occupancy and
#'   heterogeneity components), `"incidence"`, `"occupancy"`,
#'   `"heterogeneity"`, or `"all"`. The `response` column of the result calls
#'   relative-abundance dissimilarity `"relative"`.
#' @param method `"auto"` uses analytical moments and enumerates small
#'   populations when other quantities require integration. `"sample"` uses
#'   independent pools for non-analytical quantities. `"exact"` requires
#'   enumeration of quantities without an analytical result, within
#'   `exact_limit`. This controls the descriptive table only.
#' @param n_sets,pools Uniform combinations per pool, and number of pools,
#'   for non-analytical columns of the descriptive table.
#' @param exact_limit Maximum number of combinations to enumerate at an order
#'   for the descriptive table.
#' @param seed Optional random seed.
#' @param lonlat Interpret coordinates as longitude and latitude in degrees.
#' @param threshold_limit Maximum number of nonzero abundance thresholds for
#'   exact covariance of minimum-abundance indicators.
#' @param geographic Include geographic spread. Requires coordinates.
#' @param sampling Find a sampling plan. By default, `TRUE` for `"abundance"`
#'   and `"incidence"` responses. Otherwise only the descriptive table is
#'   returned.
#' @param methods Sampling methods to compare, from `"uniform"`, `"species"`
#'   and `"environmental"`.
#' @param tolerance Largest accepted error in means, standard deviations,
#'   species contributions and joint moments, as a fraction of the population
#'   standard deviation (or of total expected sharing).
#' @param distribution_tolerance Largest accepted difference in cumulative
#'   probability.
#' @param level Joint confidence of all criteria over all checks.
#' @param min_r2 Smallest explained variation that a model should represent
#'   reliably, used with the number of predictors to find the combinations for
#'   models. Use `NULL` for the smallest representative sample.
#' @param agreement Correlation between the predictions of a model fitted to the
#'   recommended combinations and those of a model fitted to all combinations.
#' @param position Environmental position of the planned model, `"linear"` or
#'   `"nonlinear"`.
#' @param min_information Smallest response variance, relative to pairs,
#'   that counts as informative. Zero accepts any variation.
#' @param min_sharing Smallest share of combinations with a species in common
#'   for an order to be recommended for modelling. Zero removes the limit.
#' @param min_groups Smallest number of combinations without a site in common
#'   for an order above two to be recommended for modelling. Zero removes the
#'   limit.
#' @param max_sets Optional limit on combinations per order.
#' @param memory_gib Memory available to use the combinations, in GiB. By
#'   default, the physical memory of the computer when it can be determined.
#' @param control Optional list of advanced settings: `min_sets` (first budget,
#'   1000), `reference_sets` (independent pool, 4096), `min_event` (effective
#'   combinations sharing a species, 50), `min_cell` (effective combinations
#'   per joint cell, 5), `cell_support` (smallest population share of a cell
#'   that must be represented, 0.01), `projections` (32), `max_looks` (12) and
#'   `forecast` (`TRUE`). With `forecast = FALSE`, checks start at `min_sets`
#'   instead of the forecast budget.
#' @return An order data frame of class `zeta_order_information`, with one row
#'   per response and evaluated order. [summary()] gives the sampling plan by
#'   order, the largest order worth modelling (`max_model_order`), and the
#'   largest informative, representative and computationally feasible orders. Pass the object as `sampling` to [msgdum()],
#'   [msgdum_components()] or [zeta_partition()] to analyse the recommended
#'   combinations, or extract them with [zeta_sampling_sets()].
#'
#' @section Assumptions and limitations:
#'   Representativeness concerns combinations of the observed sites. It does
#'   not make the sites representative of a region, and more combinations do
#'   not add sites. It also does not guarantee precise coefficients in a
#'   particular model. Use [msgdum_information()] to assess the numerical
#'   precision of MS-GDUM transformations.
#' @references
#'   McGeoch, M. A. et al. (2019). Measuring continuous compositional change using decline and decay in zeta diversity. *Ecology* 100, e02832. \doi{10.1002/ecy.2832}.
#'
#'   Massart, P. (1990). The tight constant in the Dvoretzky-Kiefer-Wolfowitz inequality. *The Annals of Probability* 18, 1269-1283. \doi{10.1214/aop/1176990746}.
#' @seealso [zeta_sampling_sets()], [msgdum_information()]
#' @examples
#' sim <- simulate_metacommunity(40, 30, seed = 12)
#' info <- zeta_order_information(sim$community, sim$environment, order = 2:4, seed = 12)
#' summary(info)
#' plot(info)
#' sets <- zeta_sampling_sets(info, order = 3)
#' dim(sets$idx)
#' @export
zeta_order_information <- function(community, environment = NULL,
    coordinates = NULL, order = NULL, type = "abundance", method = "auto",
    n_sets = 1000L, pools = 4L, exact_limit = 5000L, seed = NULL,
    lonlat = FALSE, threshold_limit = 256L,
    geographic = !is.null(coordinates), sampling = type %in% c("abundance", "incidence"),
    methods = c("uniform", "species", "environmental"),
    tolerance = .1, distribution_tolerance = .05, level = .95,
    min_r2 = .05, agreement = .95, position = c("linear", "nonlinear"), min_information = 1e-4, min_sharing = .15, min_groups = 15,
    max_sets = Inf, memory_gib = NULL, control = list()) {
  type <- match.arg(type, c("abundance", "incidence", "occupancy", "heterogeneity", "all"))
  response <- if (type == "abundance") "relative" else type
  if (anyNA(community)) stop("Community values must be finite.")
  community <- .conditional_community(community)
  n <- nrow(community)
  if (n < 2L) stop("At least two sites are required.")
  .coverage_flag(geographic, "geographic")
  .coverage_flag(sampling, "sampling")
  if (geographic && is.null(coordinates)) stop("Geographic spread requires coordinates.")
  position <- match.arg(position)
  xy <- if (geographic) coordinates
  settings <- if (sampling) .rep_settings(methods, tolerance, distribution_tolerance, level,
                                          min_information, max_sets, memory_gib, control, min_r2,
                                          agreement, position, min_sharing, min_groups)
  # No species can be shared above maximum occupancy, and one set has no variation.
  upper <- max(2L, min(n - 1L, max(colSums(community > 0))))
  automatic <- is.null(order)
  if (automatic) order <- .rep_order_grid(upper)
  if (!length(order) || anyDuplicated(order)) stop("Provide distinct orders.")
  order <- vapply(order, .zeta_order_integer, integer(1L), n = n, minimum = 2L)
  describe <- function(k) .zeta_order_information_base(community = community,
    environment = environment, coordinates = xy, orders = k, response = response,
    method = method, combinations = n_sets, pools = pools, exact_limit = exact_limit,
    lonlat = lonlat, threshold_limit = threshold_limit)
  run <- function() {
    # Drawn without advancing the stream, so plans do not depend on which
    # orders are described and descriptive values do not depend on planning.
    plan_seed <- withr::with_preserve_seed(sample.int(.Machine$integer.max, 1L))
    out <- describe(order)
    if (!sampling) return(out)
    settings$projection_seed <- settings$seed <- plan_seed
    plan <- .rep_plan(community, environment, xy, lonlat, order, response, settings,
                      if (automatic) upper else NULL)
    extra <- setdiff(plan$table$order, order)
    if (length(extra)) {
      refined <- describe(extra)
      detail <- rbind(attr(out, "environment_detail"), attr(refined, "environment_detail"))
      candidates <- attr(out, "candidate_orders")
      more <- attr(refined, "candidate_orders")
      out <- rbind(as.data.frame(out), as.data.frame(refined))
      out <- out[order(out$order), ]
      rownames(out) <- NULL
      class(out) <- c("zeta_order_information", "data.frame")
      if (!is.null(detail)) attr(out, "environment_detail") <- detail[order(detail$order), ]
      attr(out, "candidate_orders") <- if (!is.null(candidates))
        lapply(stats::setNames(names(candidates), names(candidates)),
               function(r) sort(c(candidates[[r]], more[[r]])))
    }
    attr(out, "sampling_plan") <- plan
    out
  }
  if (is.null(seed)) run() else withr::with_seed(seed, run())
}

.rep_settings <- function(methods, tolerance, distribution_tolerance, confidence,
                          min_information, max_sets, memory_gib, control,
                          min_r2 = .05, agreement = .95, position = "linear",
                          min_sharing = .15, min_groups = 15) {
  methods <- match.arg(methods, c("uniform", "species", "environmental"), several.ok = TRUE)
  .coverage_fraction(confidence, "level")
  if (confidence == 1) stop("`level` must be less than one.")
  .coverage_scalar(tolerance, "tolerance", 0)
  .coverage_fraction(distribution_tolerance, "distribution_tolerance")
  .coverage_scalar(min_information, "min_information", 0, TRUE)
  if (!is.null(min_r2)) .open_fraction(min_r2, "min_r2")
  .open_fraction(agreement, "agreement")
  .coverage_scalar(min_sharing, "min_sharing", 0, TRUE)
  if (min_sharing > 1) stop("`min_sharing` must not exceed one.")
  .coverage_scalar(min_groups, "min_groups", 0, TRUE)
  if (!is.numeric(max_sets) || length(max_sets) != 1L || is.na(max_sets) || max_sets < 1)
    stop("`max_sets` must be a positive number.")
  if (is.null(memory_gib)) memory_gib <- .physical_memory_gib()
  if (!is.numeric(memory_gib) || length(memory_gib) != 1L || is.na(memory_gib) || memory_gib <= 0)
    stop("memory_gib must be positive.")
  defaults <- list(min_sets = 1000L, reference_sets = 4096L, min_event = 50, min_cell = 5,
                   cell_support = .01, projections = 32L, max_looks = 12L, forecast = TRUE)
  if (!is.list(control) || (length(control) && (is.null(names(control)) ||
      any(!names(control) %in% names(defaults)) || anyDuplicated(names(control)))))
    stop("`control` accepts: ", paste(names(defaults), collapse = ", "), ".")
  defaults[names(control)] <- control
  for (i in c("min_sets", "projections", "max_looks"))
    defaults[[i]] <- .set_design_integer(defaults[[i]], i)
  defaults$reference_sets <- .set_design_integer(defaults$reference_sets, "reference_sets", 500L)
  .coverage_scalar(defaults$min_event, "min_event", 0)
  .coverage_scalar(defaults$min_cell, "min_cell", 0)
  .coverage_fraction(defaults$cell_support, "cell_support")
  .coverage_flag(defaults$forecast, "forecast")
  c(list(methods = methods, tolerance = tolerance, distribution_tolerance = distribution_tolerance,
         confidence = confidence, min_information = min_information, max_sets = max_sets,
         min_r2 = min_r2, agreement = agreement, position = position, min_sharing = min_sharing, min_groups = min_groups,
         memory_gib = memory_gib, alpha = .5), defaults)
}

.physical_memory_gib <- function() {
  bytes <- tryCatch(if (file.exists("/proc/meminfo")) {
    line <- grep("^MemTotal:", readLines("/proc/meminfo"), value = TRUE)
    as.numeric(gsub("[^0-9]", "", line)) * 1024
  } else if (identical(Sys.info()[["sysname"]], "Darwin")) {
    as.numeric(system2("sysctl", c("-n", "hw.memsize"), stdout = TRUE, stderr = FALSE)[1L])
  } else NA_real_, error = function(e) NA_real_, warning = function(e) NA_real_)
  if (length(bytes) == 1L && is.finite(bytes) && bytes > 0) bytes / 1024^3 else Inf
}

.rep_order_grid <- function(upper) {
  if (upper <= 31L) return(seq.int(2L, upper))
  unique(c(2:10, as.integer(round(exp(seq(log(10), log(upper), length.out = 16L))))))
}

.rep_plan <- function(community, environment, coordinates, lonlat, orders, response, settings,
                      upper = NULL) {
  responses <- switch(response, incidence = "incidence",
    all = c("relative", "occupancy", "heterogeneity", "incidence"),
    c("relative", "occupancy", "heterogeneity"))
  ctx <- .rep_context(community, environment, coordinates, lonlat, responses)
  main <- if (response == "all") c("relative", "incidence") else response
  # Seeds depend only on the order, so adding orders leaves others unchanged.
  order_seeds <- matrix(.rep_seeds(settings$seed, 4L * ctx$n), ncol = 4L, byrow = TRUE)
  seeds_for <- function(k) order_seeds[k, ]
  pair_total <- choose(ctx$n, 2)
  pair_exact <- .rep_exact(ctx, 2L)
  pairwise <- if (pair_total <= 2e6) {
    list(variance = .rep_enumerate_variance(ctx, 2L, pair_exact, pair_total), variance_se = rep(0, 5L))
  } else .rep_reference(ctx, 2L, pair_exact, settings, seeds_for(2L)[1L])[c("variance", "variance_se")]
  results <- list()
  evaluate <- function(k) {
    key <- as.character(k)
    if (is.null(results[[key]])) results[[key]] <<- .rep_order(ctx, k, main, pairwise, settings, seeds_for(k))
    results[[key]]$row$representative %in% TRUE
  }
  worth <- function(k) {
    evaluate(k)
    is.na(.rep_modelling(results[[as.character(k)]]$row, ctx$n, settings))
  }
  # Locate the largest order that meets a condition between grid points.
  refine <- function(condition) {
    met <- vapply(orders, condition, logical(1L))
    higher <- if (any(met)) orders[orders > max(orders[met])]
    if (is.null(upper) || !length(higher)) return(invisible())
    low <- max(orders[met])
    high <- min(higher)
    while (high - low > 1L) {
      middle <- (low + high) %/% 2L
      if (condition(middle)) low <- middle else high <- middle
    }
  }
  refine(evaluate)
  refine(worth)
  results <- results[order(as.integer(names(results)))]
  bind <- function(field) {
    d <- do.call(rbind, lapply(results, `[[`, field))
    if (!is.null(d)) rownames(d) <- NULL
    d
  }
  table <- bind("row")
  table$independent_groups <- ctx$n / table$order
  table$model_limit <- vapply(seq_len(nrow(table)), function(i) .rep_modelling(table[i, ], ctx$n, settings), "")
  table$modelling <- is.na(table$model_limit)
  highest <- function(x) if (any(x %in% TRUE)) max(table$order[x %in% TRUE]) else NA_integer_
  top <- highest(table$modelling)
  structure(list(table = table, methods = bind("methods"), history = bind("history"),
    criteria = bind("quantities"),
    max_compositional_order = highest(table$information == "informative"),
    max_representative_order = highest(table$representative),
    max_feasible_order = highest(table$feasible), max_model_order = top,
    recommended_orders = intersect(sort(unique(c(2L, 3L, top))), table$order[table$modelling]),
    responses = responses, settings = settings, strata = ctx$strata, presence = ctx$presence, n_sites = ctx$n,
    structural_maximum = as.integer(min(ctx$n - 1L, max(ctx$occupancy))),
    community_id = .rep_community_id(community), model_fits = 0L), class = "zeta_sampling_plan")
}

# Reason why an order is not recommended for modelling, or NA when it is.
.rep_modelling <- function(row, n, settings) {
  percent <- function(v) paste0(format(100 * v, digits = 3), "%")
  if (!row$feasible %in% TRUE) return(row$reason)
  if (row$sharing_probability < settings$min_sharing) {
    return(paste("Fewer than", percent(settings$min_sharing), "of combinations share a species."))
  }
  if (row$order > 2L && n / row$order < settings$min_groups) {
    return(paste("The sites form fewer than", format(settings$min_groups), "combinations without a site in common."))
  }
  NA_character_
}

.rep_community_id <- function(community) {
  rlang::hash(list(dim(community), unname(which(community > 0)), round(unname(rowSums(community)), 8L)))
}

.rep_information <- function(ref, pairwise, main, settings) {
  i <- match(main, c("zeta", "incidence", "relative", "occupancy", "heterogeneity"))
  limit <- settings$min_information * pairwise$variance[i]
  estimate <- ref$variance[i]
  error <- 3 * sqrt(ref$variance_se[i]^2 + (settings$min_information * pairwise$variance_se[i])^2)
  ratio <- ifelse(pairwise$variance[i] > 0, estimate / pairwise$variance[i], NA_real_)
  state <- if (any(estimate - error > limit & estimate > 1e-24)) "informative" else
    if (all(estimate + error <= limit) && all(pairwise$variance[i] > 0)) "negligible" else "unresolved"
  list(state = state, ratio = if (all(is.na(ratio))) NA_real_ else max(ratio, na.rm = TRUE))
}

.rep_order <- function(ctx, k, main, pairwise, settings, seeds) {
  n <- ctx$n
  log_possible <- lchoose(n, k)
  possible <- if (log_possible < log(2^53)) round(choose(n, k)) else exp(log_possible)
  index_limit <- floor(.Machine$integer.max / k)
  row <- data.frame(order = k, possible = possible, information = NA_character_,
    information_ratio = NA_real_, sharing_probability = NA_real_, method = NA_character_,
    required_sets = NA_real_, representative_sets = NA_real_, model_sets = NA_real_, effective_sets = NA_real_, representative = NA,
    composition_error = NA_real_, environment_error = NA_real_, joint_error = NA_real_,
    distribution_bound = NA_real_, joint_cells = NA_real_, sharing_draws = NA_real_,
    looks = NA_integer_, index_limit = index_limit, index_feasible = NA,
    minimum_memory_gib = NA_real_, estimated_peak_gib = NA_real_, resources = NA_character_,
    feasible = FALSE, status = NA_character_, limiting = NA_character_, reason = NA_character_,
    seed = NA_integer_)
  finish <- function(status, reason, extra = list()) {
    row$status <- status
    row$reason <- reason
    c(list(row = row), extra)
  }
  support <- zeta_order_support(ctx$q, k)
  constant <- all(ctx$q == rep(ctx$q[1L, ], each = n))
  if (k == n || support$sharing_upper == 0 || constant) {
    row$information <- "absent"
    row$sharing_probability <- if (support$sharing_upper == 0) 0 else 1
    return(finish("no_variation", if (k == n) "Only one combination exists." else if (constant)
      "All sites have the same composition." else "No species occupies enough sites to be shared."))
  }
  exact <- .rep_exact(ctx, k, support)
  small <- possible <= settings$min_sets
  if (small) {
    idx <- coverage_enumerate_cpp(n, k, possible)
    batch <- .rep_values(idx, ctx, exact)
    v <- batch$values[, 1:5, drop = FALSE]
    population <- list(variance = colMeans(sweep(v, 2L, colMeans(v))^2), variance_se = rep(0, 5L))
    row$sharing_probability <- mean(batch$shared > 0)
    info <- .rep_information(population, pairwise, main, settings)
    if (info$state == "unresolved" && max(population$variance[main]) < 1e-24) info$state <- "absent"
  } else {
    ref <- .rep_reference(ctx, k, exact, settings, seeds[1L])
    row$sharing_probability <- min(max(ref$estimate$sharing, exact$sharing[1L]), exact$sharing[2L])
    info <- .rep_information(ref, pairwise, main, settings)
    # Orders near the information limit need a larger pool to be classified.
    if (info$state == "unresolved") {
      settings$reference_sets <- 8L * settings$reference_sets
      ref <- .rep_reference(ctx, k, exact, settings, seeds[1L])
      info <- .rep_information(ref, pairwise, main, settings)
    }
  }
  row$information <- info$state
  row$information_ratio <- info$ratio
  if (info$state == "absent") return(finish("no_variation", "Dissimilarity is constant across all combinations."))
  if (info$state == "negligible") return(finish("negligible_variation",
    "Compositional variation is below min_information."))
  if (info$state == "unresolved") return(finish("unresolved_information",
    "Compositional variation is not resolved from zero or min_information."))
  geographic <- !is.null(ctx$distance)
  predictors <- if (is.null(ctx$env)) 0L else ncol(ctx$env)
  # Budgets whose known arrays cannot be stored are never drawn.
  memory_limit <- .rep_memory_limit(k, n, predictors, geographic, settings$memory_gib, index_limit)
  limit <- min(settings$max_sets, index_limit, memory_limit)
  limit_reason <- if (settings$max_sets == limit) "max_sets." else
    if (index_limit == limit) "the matrix index limit." else "the combinations that fit in memory."
  resources <- function(m, method) {
    f <- .rep_resources(k, m, n, predictors, geographic, settings$memory_gib)
    for (i in names(f)) row[[i]] <<- f[[i]]
    row$feasible <<- row$representative && f$index_feasible && f$resources != "infeasible"
  }
  enumerate <- function(methods = NULL) {
    row$method <<- "exact"
    row$required_sets <<- row$representative_sets <<- row$effective_sets <<- possible
    row$representative <<- TRUE
    row$composition_error <<- 0
    row$distribution_bound <<- 0
    if (!is.null(ctx$env)) row$environment_error <<- row$joint_error <<- 0
    row$looks <<- 0L
    resources(possible, "exact")
    finish(if (row$feasible) "exact" else "memory_infeasible",
           if (row$feasible) "All combinations are used." else "Storing all combinations exceeds memory.",
           list(methods = methods))
  }
  if (small && possible <= limit) return(enumerate())
  if (small) return(finish("resource_limit", paste("All combinations exceed", limit_reason)))

  forecasts <- lapply(c(uniform = "uniform", species = "species"), function(m) {
    .rep_forecast(ref$estimate, ref$space, settings, m, ref$draws)
  })
  methods <- data.frame(order = k, method = settings$methods, forecast_sets = NA_real_,
    limiting = NA_character_, variance_ratio = NA_real_, checked_sets = NA_real_,
    status = "forecast", selected = FALSE)
  for (i in seq_len(nrow(methods))) {
    m <- methods$method[i]
    f <- forecasts[[if (m == "species") "species" else "uniform"]]
    if (m == "environmental") {
      ratio <- .rep_environmental_ratio(ctx, k, ref$space, seeds[2L])
      if (is.null(ratio)) {
        methods$status[i] <- "not_applicable"
        next
      }
      methods$variance_ratio[i] <- stats::median(ratio$ratio)
      inflation <- ratio$upper
      # Stratification can lower moment errors. It cannot raise the count of
      # rare events or relax the distribution bound.
      crit <- .rep_critical(1L, length(inflation), length(ref$space$grids), settings$confidence)
      moment <- crit$z^2 * ref$estimate$uniform_variance * inflation / settings$tolerance^2
      f$need[c("mean", "sd", "species", "joint")] <- vapply(c("mean", "sd", "species", "joint"), function(kind) {
        max(moment[ref$space$quantities$kind == kind], 0)
      }, numeric(1L))
      f$draws <- max(f$need)
      f$limiting <- names(f$need)[which.max(f$need)]
    } else methods$variance_ratio[i] <- if (m == "uniform") 1 else
      stats::median((ref$estimate$variance / ref$estimate$uniform_variance)[ref$estimate$uniform_variance > 0])
    methods$forecast_sets[i] <- .rep_block * ceiling(max(settings$min_sets, 1.1 * f$draws) / .rep_block)
    methods$limiting[i] <- f$limiting
  }
  # Independent unit-weight draws are simplest, so other methods must save at least a tenth.
  penalty <- ifelse(methods$method == "uniform", 1, 1 / .9)
  ranked <- order(methods$forecast_sets * penalty)
  ranked <- ranked[is.finite(methods$forecast_sets[ranked])]
  if (possible <= min(methods$forecast_sets[ranked]) && possible <= limit) {
    methods$status[ranked] <- "exact_is_cheaper"
    return(enumerate(methods))
  }
  history <- quantities <- NULL
  best <- NULL
  for (i in ranked) {
    m <- methods$method[i]
    if (methods$forecast_sets[i] > limit) {
      methods$status[i] <- "resource_limit"
      methods$checked_sets[i] <- 0
      next
    }
    start <- if (settings$forecast) methods$forecast_sets[i] else
      .rep_block * ceiling(settings$min_sets / .rep_block)
    run <- .rep_run(ctx, k, m, start, min(limit, possible), ref, settings,
      seeds[if (m == "species") 3L else 4L], if (m == "environmental") inflation else 1)
    methods$status[i] <- run$status
    methods$checked_sets[i] <- run$draws
    history <- rbind(history, cbind(order = k, method = m, run$history))
    # Once the next budget would reach the population, enumeration is cheaper.
    if (run$status == "resource_limit" && possible <= min(limit, run$needed)) {
      methods$status[i] <- "exact_is_cheaper"
      return(enumerate(methods))
    }
    best <- list(run = run, i = i)
    if (run$status == "representative") break
  }
  if (is.null(best)) {
    row$required_sets <- min(methods$forecast_sets, na.rm = TRUE)
    row$limiting <- methods$limiting[ranked[1L]]
    row$representative <- NA
    return(finish("resource_limit", paste0("The forecast of ", format(row$required_sets, big.mark = ",", scientific = FALSE),
      " combinations exceeds ", limit_reason),
      list(methods = methods)))
  }
  last <- utils::tail(best$run$history, 1L)
  row$method <- methods$method[best$i]
  row$limiting <- methods$limiting[best$i]
  row$effective_sets <- last$effective_draws
  for (j in c("composition_error", "environment_error", "joint_error", "distribution_bound",
              "joint_cells", "sharing_draws")) row[[j]] <- last[[j]]
  row$looks <- nrow(best$run$history)
  row$seed <- seeds[if (row$method == "species") 3L else 4L]
  ok <- best$run$status == "representative"
  row$required_sets <- if (ok) best$run$draws else best$run$needed
  if (ok) row$representative_sets <- best$run$draws
  extra <- list(methods = methods, history = history,
                quantities = cbind(order = k, method = row$method, best$run$quantities))
  if (!ok) {
    row$representative <- NA
    return(finish(best$run$status, switch(best$run$status,
      benchmark_mismatch = "Sampled values disagree with exact or independent values.",
      precision_not_reached = "Criteria were not met within the allowed checks.",
      resource_limit = paste("The next budget exceeds", limit_reason)), extra))
  }
  # The model budget extends the checked sample with blocks from the same seed.
  # Species-informed weights cannot exceed 1 / alpha, which bounds the variance.
  p <- .precision_coefficients(if (is.null(ctx$env)) 0 else ncol(ctx$env), settings$position,
                               !is.null(ctx$distance))
  row$model_sets <- if (is.null(settings$min_r2)) 0 else
    .precision_sets(p, settings$min_r2, settings$agreement, if (row$method == "species") 1 / settings$alpha else 1)
  row$required_sets <- .rep_block * ceiling(max(best$run$draws, row$model_sets) / .rep_block)
  row$effective_sets <- row$effective_sets * row$required_sets / best$run$draws
  if (possible <= row$required_sets && possible <= limit) return(enumerate(methods))
  methods$selected[best$i] <- TRUE
  extra$methods <- methods
  row$representative <- TRUE
  resources(row$required_sets, row$method)
  if (row$required_sets > limit) {
    row$feasible <- FALSE
    return(finish("resource_limit", paste0("The ", format(row$required_sets, big.mark = ",", scientific = FALSE),
      " combinations recommended for models exceed ", limit_reason), extra))
  }
  finish(if (row$feasible) "representative" else "memory_infeasible",
    if (!row$feasible) "Storing the combinations exceeds memory." else
      if (row$resources == "uncertain") "Criteria met. Peak memory could exceed the budget." else "Criteria met.", extra)
}

# Payloads are known array sizes. The peak multiplies them by the largest ratio
# (8.6 to 13) measured when fitting msgdum() in fresh R processes with dense
# designs, so it is an estimate.
.rep_peak_factor <- 13

.rep_memory_limit <- function(k, n, predictors, geographic, memory_gib, index_limit) {
  fits <- function(m) .rep_resources(k, m, n, predictors, geographic, memory_gib)$resources != "infeasible"
  if (fits(index_limit)) return(index_limit)
  if (!fits(1)) return(0)
  low <- 1
  high <- index_limit
  while (high - low > max(1, .001 * low)) {
    middle <- floor((low + high) / 2)
    if (fits(middle)) low <- middle else high <- middle
  }
  low
}

.rep_resources <- function(k, m, n, predictors, geographic, memory_gib) {
  minimum <- if (predictors > 0L) {
    .msgdum_feasibility(k, m, predictors, n, geographic)$minimum_memory_gib
  } else (4 * m * k + 40 * m) / 1024^3
  peak <- .rep_peak_factor * minimum
  list(index_feasible = m <= floor(.Machine$integer.max / k), minimum_memory_gib = minimum,
       estimated_peak_gib = peak, resources = if (minimum > memory_gib) "infeasible" else
         if (peak > memory_gib) "uncertain" else "feasible")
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

.zeta_plan <- function(x) {
  if (inherits(x, "zeta_sampling_plan")) return(x)
  plan <- if (inherits(x, "zeta_order_information")) attr(x, "sampling_plan")
  if (is.null(plan)) stop("Supply a result of zeta_order_information() that includes a sampling plan.", call. = FALSE)
  plan
}

.plan_row <- function(plan, order) {
  row <- plan$table[plan$table$order == order, , drop = FALSE]
  if (!nrow(row)) stop("The sampling plan does not include order ", order, ".", call. = FALSE)
  if (!isTRUE(row$feasible)) stop("The sampling plan has no usable budget at order ", order, ": ",
                                  row$reason, call. = FALSE)
  row
}

#' Extract the site combinations of a sampling plan
#'
#' Regenerates the combinations recommended by [zeta_order_information()],
#' including the sample it checked. The plan stores seeds, not combinations.
#'
#' @param x A result of [zeta_order_information()].
#' @param order One planned order.
#' @return A list with `idx`, an integer matrix with one combination of sites
#'   per row, and `weights`, which give population-level estimates under the
#'   uniform law of combinations. Weights differ from one only for
#'   species-informed sampling and must then be used in every average,
#'   distribution or model.
#' @seealso [zeta_order_information()]
#' @examples
#' sim <- simulate_metacommunity(40, 30, seed = 12)
#' info <- zeta_order_information(sim$community, order = 3, seed = 12)
#' sets <- zeta_sampling_sets(info, 3)
#' weighted.mean(zeta_sets(sim$community, sets$idx)$shared, sets$weights)
#' @export
zeta_sampling_sets <- function(x, order) {
  plan <- .zeta_plan(x)
  if (length(order) != 1L) stop("Choose one order.", call. = FALSE)
  row <- .plan_row(plan, order)
  if (row$method == "exact") {
    return(list(idx = coverage_enumerate_cpp(plan$n_sites, as.integer(order), row$required_sets),
                weights = rep(1, row$required_sets)))
  }
  .rep_draws(list(n = plan$n_sites, strata = plan$strata, presence = plan$presence),
    as.integer(order), row$method, .rep_block,
    .rep_seeds(row$seed, row$required_sets / .rep_block), plan$settings$alpha)[c("idx", "weights")]
}

# Use the checked combinations for the planned community. For a subset of its
# sites, as in cross-validation, repeat the method and budget with new draws.
.plan_sets <- function(plan, community, order) {
  if (nrow(community) == plan$n_sites && identical(.rep_community_id(community), plan$community_id))
    return(zeta_sampling_sets(plan, order))
  row <- .plan_row(plan, order)
  n <- nrow(community)
  total <- choose(n, order)
  if (total <= row$required_sets) {
    return(list(idx = coverage_enumerate_cpp(n, order, total), weights = rep(1, total)))
  }
  method <- if (row$method == "species") "species" else "random"
  m <- if (row$method == "exact") min(total, 20000) else row$required_sets
  .msgdum_sets(community, order, method, m)
}

#' @export
print.zeta_order_information <- function(x, ...) {
  plan <- attr(x, "sampling_plan")
  if (is.null(plan)) return(NextMethod())
  print(summary(plan), ...)
  cat("\nUse plot() to see the evidence and as.data.frame() for the full table.\n")
  invisible(x)
}

#' @export
summary.zeta_order_information <- function(object, ...) {
  if (!is.null(attr(object, "planning"))) {
    fields <- c("max_compositional_order", "max_environmental_order", "max_feasible_order",
                "recommended_orders", "precision_settings", "planning")
    return(stats::setNames(lapply(fields, function(f) attr(object, f)), fields))
  }
  plan <- attr(object, "sampling_plan")
  if (is.null(plan)) return(summary(as.data.frame(object), ...))
  summary(plan)
}

#' @export
summary.zeta_sampling_plan <- function(object, ...) {
  structure(object[c("max_compositional_order", "max_representative_order", "max_feasible_order",
    "max_model_order", "recommended_orders", "table", "methods", "history", "criteria", "responses", "settings",
    "structural_maximum", "n_sites", "model_fits")], class = "summary_zeta_sampling_plan")
}

#' @export
print.zeta_sampling_plan <- function(x, ...) {
  print(summary(x), ...)
  invisible(x)
}

#' @rdname zeta_order_information
#' @param x A summary of a sampling plan.
#' @param details Also print representation diagnostics for every order.
#' @param ... Unused.
#' @export
print.summary_zeta_sampling_plan <- function(x, details = FALSE, ...) {
  show <- function(v) if (is.na(v)) "none demonstrated" else v
  s <- x$settings
  cat("Site combinations to use when fitting multisite models (", x$n_sites, " sites)\n\n", sep = "")
  d <- x$table
  digits <- function(v, k = 2L) ifelse(is.na(v), "", formatC(v, format = "f", digits = k))
  count <- function(v) ifelse(is.na(v), "", formatC(v, format = "d", big.mark = ","))
  usable <- d[d$modelling, , drop = FALSE]
  if (nrow(usable)) {
    print(data.frame(order = usable$order, combinations = count(usable$required_sets),
                     sampling = unname(.method_labels[usable$method])), row.names = FALSE)
  }
  cat("\nLargest order worth modelling:", show(x$max_model_order), "\n")
  higher <- d[!d$modelling & (is.na(x$max_model_order) | d$order > x$max_model_order), , drop = FALSE]
  if (nrow(higher)) cat("Order ", higher$order[1L], ": ", higher$model_limit[1L], "\n", sep = "")
  if (details) {
    cat("Largest order with a feasible sample:", show(x$max_feasible_order), "\n")
    cat("Largest informative order evaluated:", show(x$max_compositional_order), "\n")
    cat("Largest order with representative sampling:", show(x$max_representative_order), "\n\n")
    out <- data.frame(order = d$order, status = d$status,
      representative = count(d$representative_sets), model = count(d$model_sets), effective = count(round(d$effective_sets)),
      composition = digits(d$composition_error), environment = digits(d$environment_error),
      joint = digits(d$joint_error), distribution = digits(d$distribution_bound, 3L),
      memory_gib = digits(d$minimum_memory_gib, 3L))
    if (all(out$environment == "")) out$environment <- out$joint <- NULL
    print(out, row.names = FALSE)
    cat("\n`representative` is the smallest representative sample. `model` is the number for ",
        if (is.null(s$min_r2)) "models, which was not requested.\n" else
          paste0("a model that explains ", 100 * s$min_r2, "% (agreement ", s$agreement, ").\n"), sep = "")
    cat("The recommendation is the larger of the two. Errors are upper bounds at `representative`. Limits: ", s$tolerance, " SD (composition, environment, joint), ",
        s$distribution_tolerance, " (distribution), ", 100 * s$confidence, "% joint confidence.\n", sep = "")
  }
  bad <- d[!d$modelling, , drop = FALSE]
  if (details && nrow(bad)) {
    cat("\nOrders not recommended for modelling\n")
    for (r in unique(bad$model_limit)) cat("  ", paste(bad$order[bad$model_limit == r], collapse = ", "), ": ", r, "\n", sep = "")
  }
  invisible(x)
}
