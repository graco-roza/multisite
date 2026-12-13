#' Estimate a pilot-based combination budget for additive MS-GDUM
#'
#' Compare sampling variability across independent uniform combination fits
#' with variability across site-level Bayesian bootstrap refits. All fits use
#' the same observed sites, environmental basis and ridge penalty.
#'
#' @inheritParams msgdum
#' @param orders Zeta orders to diagnose (default two).
#' @param pilot_sets Uniform combinations per pilot fit (default 1,000).
#' @param repeats Independent pilot fits per order (default 12, minimum three).
#' @param site_sets Combinations per site bootstrap refit (default four times
#'   `pilot_sets`, minimum `pilot_sets`). The reference fit enumerates the
#'   population when this budget covers it. The bootstrap still draws weighted
#'   combinations and uses the actual reference-fit group count.
#' @param site_draws Site bootstrap refits (default 30, minimum three). At least
#'   95% must converge for an estimate.
#' @param relative_error Target ratio of numerical SD to site bootstrap SD
#'   (default 0.10). Under independent additive variance components, this
#'   corresponds to about 1% additional variance.
#' @param absolute_error Minimum target numerical SD on the logit scale
#'   (default 0.001). This relaxes the relative target for effects with small
#'   site bootstrap SD.
#' @param n_grid Evaluation points per effect curve (default 41).
#' @param cores Number of bootstrap workers (default one).
#' @param seed Random seed (default 123). Use `NULL` for the current RNG state.
#' @return A `msgdum_budget` object with an order-level `summary` and
#'   term-level `terms` data frame. The summary records the recommended budget,
#'   limiting terms, whether exact enumeration is recommended, the index matrix
#'   size in GiB, and pilot and bootstrap convergence counts. The term table
#'   reports Monte Carlo and site bootstrap SDs, their ratio, the controlling
#'   tolerance, the SD divided by its target, and projected counts before and
#'   after accounting for exact enumeration. Use `summary()` to retrieve the
#'   order-level table and `plot()` to identify terms above their pilot target.
#' @details For each term, the target SD is the larger of
#'   `relative_error * site_sd` and `absolute_error`. The extrapolated count is
#'   `ceiling(pilot_sets * (mc_sd / target_sd)^2)`. The recommendation uses
#'   the largest term requirement, with the pilot count as a floor. If
#'   enumerating all groups would require fewer evaluations, use that count.
#'   Exact enumeration removes combination sampling variability. A recommendation
#'   above the supported index matrix size is returned with a warning.
#'
#'   The diagnostic evaluates the intercept, position and spread effects, and
#'   geographic spread when included. It uses a coefficient for each linear
#'   position term. For curves, SD is the square root of the mean variance
#'   across a fixed grid on the fitted scale, separately for each effect.
#'
#'   Independent uniform random fits draw with replacement. The provisional
#'   extrapolation assumes numerical SD declines with the inverse square root
#'   of the number of draws, without a finite population correction. Verify
#'   the recommendation with independent fits. Site bootstrap SD includes
#'   residual combination variability, so the ratio can be optimistic.
#'   This assesses numerical precision conditional on the fitted basis and
#'   ridge. It offers no simultaneous pointwise guarantee or assessment of
#'   bias, predictive accuracy, or ecological identifiability.
#' @seealso [msgdum_sampling()] for pre-fit environmental coverage,
#'   [msgdum_bootstrap()] for site-level uncertainty, and [msgdum_effects()].
#' @examples
#' sim <- simulate_metacommunity(24, 35, breadth = 1.2,
#'                               abundance_mean = 2, seed = 123)
#' budget <- msgdum_budget(sim$comm, sim$env, position = "linear",
#'                         pilot_sets = 128, site_sets = 512,
#'                         repeats = 12, site_draws = 20)
#' summary(budget)
#' plot(budget)
#' @export
msgdum_budget <- function(
    community, environment, orders = 2L, type = c("abundance", "incidence"),
    coordinates = NULL, lonlat = FALSE, geographic = FALSE,
    position = c("nonlinear", "linear"), ridge = .001,
    pilot_sets = 1000L, repeats = 12L, site_sets = 4 * pilot_sets,
    site_draws = 30L, relative_error = .10, absolute_error = .001,
    n_grid = 41L, cores = 1L, seed = 123L) {
  type <- match.arg(type)
  position <- match.arg(position)
  pilot_sets <- .set_design_integer(pilot_sets, "pilot_sets", 2L)
  repeats <- .set_design_integer(repeats, "repeats", 3L)
  site_sets <- .set_design_integer(site_sets, "site_sets", pilot_sets)
  site_draws <- .set_design_integer(site_draws, "site_draws", 3L)
  n_grid <- .set_design_integer(n_grid, "n_grid", 2L)
  cores <- .set_design_integer(cores, "cores")
  .coverage_scalar(relative_error, "relative_error", 0)
  if (relative_error >= 1) stop("`relative_error` must be less than one.", call. = FALSE)
  .coverage_scalar(absolute_error, "absolute_error", 0)
  if (!length(orders)) stop("Supply at least one zeta order.", call. = FALSE)
  orders <- unique(vapply(orders, .zeta_order_integer, integer(1L),
                          n = nrow(community), minimum = 2L))

  run <- function() {
    out <- lapply(orders, function(k) {
      total <- round(choose(nrow(community), k))
      m <- min(pilot_sets, total)
      reference_size <- min(site_sets, total)
      .coverage_check_size(reference_size, k)
      reference <- msgdum(community, environment, order = k, type = type,
        coordinates = coordinates, lonlat = lonlat, geographic = geographic,
        position = position, ridge = ridge,
        sampling = if (reference_size == total) "exact" else "random",
        n_sets = reference_size)
      check_fit <- function(fit, label) {
        if (!isTRUE(fit$converged) || isTRUE(fit$constant)) {
          stop(label, " failed to converge or has a constant response at order ", k, ".",
               call. = FALSE)
        }
      }
      check_fit(reference$engine, "Reference fit")
      boot <- msgdum_bootstrap(reference, draws = site_draws, cores = cores,
                              seed = sample.int(.Machine$integer.max, 1L))
      b <- boot$results[[as.character(k)]]
      converged <- which(b$converged)
      if (length(converged) < ceiling(.95 * site_draws)) {
        stop("Only ", length(converged), " of ", site_draws,
             " site bootstrap refits converged at order ", k, ".", call. = FALSE)
      }
      site <- lapply(converged, function(i) {
        .budget_effects(reference, b$coefficients[i, ], n_grid)
      })
      pilot_exact <- m == total
      mc <- if (pilot_exact) {
        rep(list(.budget_effects(reference, reference$engine$coef, n_grid)), 2L)
      } else {
        settings <- reference$settings
        sites <- seq_len(nrow(settings$community))
        lapply(seq_len(repeats), function(i) {
          prepared <- .msgdum_prepare(settings, sites, "random", m,
                                     reference = reference$training$base)
          fit <- .msgdum_fit(settings, prepared)
          check_fit(fit, paste("Pilot fit", i))
          .budget_effects(reference, fit$coef, n_grid)
        })
      }

      tab <- .budget_compare(mc, site, relative_error, absolute_error)
      tab$order <- k
      tab$pilot_sets <- m
      tab$extrapolated_sets <- ceiling(m * tab$scaled_error^2)
      tab$estimated_sets <- pmin(total, tab$extrapolated_sets)
      recommended <- max(m, tab$estimated_sets)
      exact <- is.finite(total) && recommended == total
      exceeds_limit <- recommended > .Machine$integer.max %/% k
      limiting <- if (pilot_exact) integer() else which(tab$scaled_error == max(tab$scaled_error))
      if (exceeds_limit) {
        warning("Order ", k, ": the recommended ",
                if (exact) "enumeration" else "sample",
                " exceeds the supported combination index matrix size.", call. = FALSE)
      }
      list(summary = data.frame(
        order = k, pilot_sets = m, pilot_converged = if (pilot_exact) 0L else repeats,
        site_sets = nrow(reference$training$design$idx), site_draws = site_draws,
        site_converged = length(converged),
        site_failed = site_draws - length(converged), recommended_sets = recommended,
        possible = total, pilot_exact = pilot_exact, exact = exact,
        exceeds_index_limit = exceeds_limit, index_memory_gib = recommended * (4 * k) / 1024^3,
        max_scaled_error = max(tab$scaled_error),
        limiting_term = if (length(limiting)) paste(tab$term[limiting], collapse = ", ") else NA_character_,
        limiting_tolerance = if (length(limiting)) paste(unique(tab$tolerance_source[limiting]),
                                                        collapse = ", ") else NA_character_,
        status = if (exact) "exact_enumeration" else "provisional"
      ), terms = tab)
    })
    structure(list(summary = do.call(rbind, lapply(out, "[[", "summary")),
                   terms = do.call(rbind, lapply(out, "[[", "terms")),
                   relative_error = relative_error, absolute_error = absolute_error),
              class = "msgdum_budget")
  }
  if (is.null(seed)) run() else withr::with_seed(seed, run())
}

.budget_effects <- function(model, coefficients, n_grid) {
  model$engine$coef[] <- coefficients
  e <- msgdum_effects(model, n_grid = n_grid)
  position <- split(if (e$linear) e$position$estimate else e$position$contribution,
                    e$position$predictor)
  spread <- split(e$spread$transformation, e$spread$predictor)
  out <- c(list(intercept = unname(coefficients[1L])),
           stats::setNames(position, paste0("position:", names(position))),
           stats::setNames(spread, paste0("spread:", names(spread))))
  if (model$engine$has_distance) {
    spline <- model$training$design$dist_basis
    bounds <- attr(spline, "Boundary.knots")
    basis <- stats::predict(spline, seq(bounds[1L], bounds[2L], length.out = n_grid))
    basis <- sweep(basis, 2L, basis[1L, ], "-")
    columns <- match(paste0("distance_f", seq_len(ncol(basis))), names(model$engine$coef))
    out$geography <- drop(basis %*% coefficients[columns])
  }
  out
}

.budget_compare <- function(mc, site, relative_error, absolute_error) {
  rms_sd <- function(x, term) {
    values <- do.call(rbind, lapply(x, "[[", term))
    sqrt(mean(apply(values, 2L, stats::var)))
  }
  terms <- names(mc[[1L]])
  a <- vapply(terms, function(term) rms_sd(mc, term), numeric(1L), USE.NAMES = FALSE)
  b <- vapply(terms, function(term) rms_sd(site, term), numeric(1L), USE.NAMES = FALSE)
  relative <- relative_error * b
  tolerance <- pmax(relative, absolute_error)
  data.frame(term = terms, mc_sd = a, site_sd = b, tolerance = tolerance,
             tolerance_source = ifelse(relative < absolute_error, "absolute", "relative"),
             scaled_error = a / tolerance, relative_mc_error = ifelse(b > 0, a / b, NA_real_))
}

#' @export
summary.msgdum_budget <- function(object, ...) {
  object$summary
}

#' @export
print.msgdum_budget <- function(x, ...) {
  cat("MS-GDUM numerical precision diagnostic\n")
  cat("Relative MC error target:", x$relative_error, "\n")
  cat("Absolute numerical SD tolerance:", x$absolute_error, "\n\n")
  print(x$summary, row.names = FALSE)
  invisible(x)
}

#' @export
plot.msgdum_budget <- function(x, ...) {
  d <- x$terms
  d$effect <- sub(":.*", "", d$term)
  ggplot2::ggplot(d, ggplot2::aes(x = .data$scaled_error, y = .data$term,
                                 colour = .data$effect)) +
    ggplot2::geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_point(size = 2.8) +
    ggplot2::facet_wrap(ggplot2::vars(.data$order), scales = "free_y") +
    ggplot2::scale_colour_manual(values = c(intercept = "#252525", position = "#B7789B",
                                            spread = "#32788E", geography = "#438B79")) +
    ggplot2::labs(x = "Pilot numerical SD / target SD", y = NULL, colour = NULL) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(legend.position = "bottom", strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold"))
}
