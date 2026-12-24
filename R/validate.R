#' Predictions of a multi-site GDUM
#'
#' Fitted dissimilarity (or linear predictor) of the sets of a design, as in the observed versus predicted
#' plots of generalised dissimilarity models.
#'
#' @param fit An original or extended GDUM fit from \code{\link{msgdum_fit}} or
#'   \code{\link{msgdum_fit_position}}.
#' @param design A matching original or extended design. Reuse the training
#'   reference when constructing evaluation sets.
#' @param type `"response"` (default; expected dissimilarity) or `"link"` (linear predictor, the "predicted ecological distance").
#' @return A numeric vector with one value per set.
#' @export
#'
#' @section Assumptions and limitations:
#'   Build an evaluation design using the training basis and covariate names. Predictions outside the training support should be identified before ecological interpretation.
#' @references
#'   Hernández-Carrasco, D. et al. (2026). Accounting for the influence of community turnover along environmental gradients on compositional uniqueness. *Ecology Letters* 29, e70338. \doi{10.1111/ele.70338}.
#' @examples
#' i <- seq_len(24)
#' env <- data.frame(pH = 5 + i / 10)
#' x <- cbind(diatom = 1 + i %% 7, green = pmax(i %% 6 - 1, 0),
#'            flagellate = pmax(3 - i %% 8, 0))
#' idx <- sample_sets(nrow(x), 2, n_sets = 100, seed = 12)
#' d <- msgdum_position_design(msgdum_design(env, idx), env, "nonlinear")
#' r <- msgdum_response(x, idx, "relative")
#' fit <- msgdum_fit_position(d, r$y, r$trials)
#' head(msgdum_predict(fit, d))
msgdum_predict <- function(fit, design, type = c("response", "link")) {
  type <- match.arg(type)
  if (inherits(fit, "ugdm_position_fit")) return(.position_predict(fit, design, type))
  dm <- .design_matrix(design, fit$vars, fit$has_distance)
  eta <- fit$intercept + drop(dm$Xdir %*% fit$beta) + drop(dm$Xpos %*% fit$lambda)
  if (type == "link") eta else stats::plogis(eta)
}

#' Repeated random cross-validation for the original MS-GDUM fit
#'
#' Use [msgdum_cv()] to validate a high-level fit. This advanced function
#' uses the original [msgdum_fit()] engine and exposes response and
#' evaluation weighting.
#'
#' Sets of sites share sites, so the fit to the sets used in a model overstates how well it predicts new data. This
#' function repeatedly splits the sites into training and test sites, fits the model to sets of training sites, and
#' predicts sets made only of test sites, as in the evaluation of multi-site generalised dissimilarity models
#' (a 70/30 split of the sites). Predictor standardisation and spline
#' bounds are estimated from training sites. Held-out spread bases are
#' clamped at training bounds, while position predictors retain their
#' training-scaled values.
#'
#' @param community Sites x species matrix.
#' @param environment Data frame of sites x predictors.
#' @param coordinates Optional site coordinates.
#' @param lonlat `TRUE` if `coordinates` are longitude and latitude.
#' @param order Order (number of sites per set).
#' @param component Response, see [msgdum_response()].
#' @param test_fraction Fraction of sites held out.
#' @param n_sets Number of sets for training, and for testing if `validation_n_sets` is omitted.
#' @param repeats Number of random splits.
#' @param seed Random seed.
#' @param keep_predictions If `TRUE`, the observed and predicted values of the test sets of the first split are returned.
#' @param sampling Training-set sampler, either `"conventional"` or
#'   `"species"` (see [sample_sets_species()]).
#' @param alpha Targeted mixture probability for species-informed sampling.
#' @param working_weights Response weighting mode from [msgdum_response()].
#' @param validation_sampling Held-out sampler. Use `"conventional"` to compare
#'   fits on identical held-out sets for a given split and seed.
#' @param validation_n_sets Number of held-out sets, defaulting to `n_sets`.
#' @return A list with `summary` (one row per split: `D2_train`, `D2_test` (deviance explained in the test sets relative
#'   to the mean of the training sets), `r2_train` and `r2_test` (squared Pearson correlation of observed and predicted
#'   dissimilarity), `slope_test`, the slope of observed on predicted
#'   dissimilarity through the origin, root mean squared prediction error and
#'   sampling diagnostics) and, if requested, `predictions`. Test deviance and
#'   RMSE use working and sampling weights. Correlation and slope retain their
#'   original set-level target and use sampling weights alone.
#' @export
#' @examples
#' sim <- simulate_metacommunity(n_sites = 80, n_species = 60, seed = 1)
#' v <- msgdum_validate(sim$community, sim$environment, sim$coordinates, order = 3, n_sets = 2000, repeats = 3)
#' v$summary
#'
#' @section Assumptions and limitations:
#'   Form validation sets entirely from held-out sites. Random partitions assess transfer within the sampled landscape under that split design. Use geographic blocks to examine spatial transfer.
#' @references
#'   McGeoch, M. A. et al. (2019). Measuring continuous compositional change using decline and decay in zeta diversity. *Ecology* 100, e02832. \doi{10.1002/ecy.2832}.
msgdum_validate <- function(community, environment, coordinates = NULL, lonlat = FALSE, order = 2, component = "turnover",
                          test_fraction = 0.3, n_sets = 1e4, repeats = 20, seed = 1, keep_predictions = FALSE,
                          sampling = c("conventional", "species"), alpha = 0.5,
                          working_weights = c("default", "constant"), validation_sampling = sampling, validation_n_sets = n_sets) {
  sampling <- match.arg(sampling)
  validation_sampling <- match.arg(validation_sampling, c("conventional", "species"))
  working_weights <- match.arg(working_weights)
  .check_alpha(alpha)
  community <- .as_abundance(community)
  P <- (community > 0) * 1L
  n <- nrow(community)
  environment <- as.data.frame(environment)
  if (nrow(environment) != n) stop("`community` and `environment` must have the same number of sites.")
  dm <- if (!is.null(coordinates)) site_distances(coordinates, lonlat) else NULL
  rows <- vector("list", repeats)
  preds <- NULL
  for (r in seq_len(repeats)) {
    set.seed(seed + r)
    test <- sort(sample.int(n, round(test_fraction * n)))
    train <- setdiff(seq_len(n), test)
    if (length(test) < order || length(train) < order) stop("Too few sites for this order and test fraction.")
    evaluate_sets <- function(sites, sampler, budget, draw_seed) {
      sets <- .model_sets(P[sites, , drop = FALSE], order, budget, sampler, alpha, seed = draw_seed)
      idx <- matrix(sites[sets$idx], ncol = order)
      response <- msgdum_response(community, idx, component, working_weights = working_weights)
      keep <- response$keep
      if (!any(keep)) stop("No sets have a defined response in split ", r, ".")
      sw <- sets$sampling_weights[keep]
      list(idx = idx[keep, , drop = FALSE], y = response$y[keep], trials = response$trials[keep],
           sw = sw, diagnostics = .sampling_diagnostics(sets, keep, sw))
    }
    tr <- evaluate_sets(train, sampling, n_sets, NULL)
    te <- evaluate_sets(test, validation_sampling, validation_n_sets, seed + repeats + r)
    dr <- if (!is.null(dm)) .pair_distance_range(dm[train, train, drop = FALSE]) else NULL
    dtr <- suppressWarnings(msgdum_design(environment, tr$idx, dm, dist_range = dr, basis_sites = train))
    dte <- suppressWarnings(msgdum_design(environment, te$idx, dm, reference = dtr))
    fit <- msgdum_fit(dtr, tr$y, tr$trials, sampling_weights = tr$sw)
    ptr <- msgdum_predict(fit, dtr)
    pte <- msgdum_predict(fit, dte)
    wtr <- .model_weights(length(tr$y), tr$trials, sampling_weights = tr$sw)
    wte <- .model_weights(length(te$y), te$trials, sampling_weights = te$sw)
    p0 <- stats::weighted.mean(tr$y, wtr)
    null_dev <- .binom_dev(te$y, rep(p0, length(pte)), wte)
    d2_test <- if (null_dev > 0 && !all(te$y[wte > 0] == p0)) 1 - .binom_dev(te$y, pte, wte) / null_dev else NA_real_
    rows[[r]] <- data.frame(split = r, n_train_sets = length(tr$y), n_test_sets = length(te$y),
                            D2_train = fit$D2, D2_test = d2_test,
                            r2_train = .weighted_r2(tr$y, ptr, tr$sw), r2_test = .weighted_r2(te$y, pte, te$sw),
                            slope_test = sum(te$sw * te$y * pte) / sum(te$sw * pte^2),
                            rmse_test = sqrt(stats::weighted.mean((te$y - pte)^2, wte)),
                            ess_train = unname(tr$diagnostics["ess"]), ess_test = unname(te$diagnostics["ess"]),
                            shared_train = unname(tr$diagnostics["n_shared"]), shared_test = unname(te$diagnostics["n_shared"]))
    if (keep_predictions && r == 1) {
      preds <- data.frame(observed = te$y, predicted = pte, link = msgdum_predict(fit, dte, "link"),
                          trials = te$trials, sampling_weights = te$sw)
    }
  }
  list(summary = do.call(rbind, rows), predictions = preds)
}

.weighted_r2 <- function(y, predicted, w) {
  if (length(unique(y[w > 0])) < 2L || length(unique(predicted[w > 0])) < 2L) return(NA_real_)
  .wcov(y, predicted, w)^2 / (.wcov(y, y, w) * .wcov(predicted, predicted, w))
}

#' Repeated site partitions for MS-GDUM validation
#'
#' Without coordinates, partitions use independent site permutations.
#' With projected coordinates, each partition uses contiguous bands
#' perpendicular to a random spatial direction. Every site appears once
#' per partition and block sizes differ by at most one. Spatial bands
#' are a sensitivity design and do not imply independence between blocks.
#' @param n_sites Number of observed sites.
#' @param blocks Number of validation blocks per partition.
#' @param repeats Number of independent partition draws.
#' @param coordinates Optional numeric matrix of projected site coordinates,
#'   indexed by site.
#' @param seed Optional partition seed.
#' @return Integer matrix of site-by-partition assignments.
#' @export
#'
#' @section Assumptions and limitations:
#'   Repeated folds reuse the same observed sites. Variability across partitions describes sensitivity to partitioning.
#' @references
#'   McGeoch, M. A. et al. (2019). Measuring continuous compositional change using decline and decay in zeta diversity. *Ecology* 100, e02832. \doi{10.1002/ecy.2832}.
#' @examples
#' head(msgdum_folds(18, blocks = 3, repeats = 2, seed = 4))
msgdum_folds <- function(n_sites, blocks = 5L, repeats = 10L,
                                coordinates = NULL, seed = NULL) {
  n_sites <- .set_design_integer(n_sites, "n_sites", 2L)
  blocks <- .set_design_integer(blocks, "blocks", 2L, n_sites)
  repeats <- .set_design_integer(repeats, "repeats")
  if (!is.null(coordinates)) {
    coordinates <- as.matrix(coordinates)
    if (!is.numeric(coordinates) || nrow(coordinates) != n_sites || ncol(coordinates) < 2L ||
        any(!is.finite(coordinates))) stop("Supply finite projected coordinates for every site.")
  }
  if (!is.null(seed)) set.seed(seed)
  groups <- rep(seq_len(blocks), length.out = n_sites)
  groups <- sort(groups)
  out <- vapply(seq_len(repeats), function(j) {
    index <- if (is.null(coordinates)) sample.int(n_sites) else
      order(drop(coordinates %*% stats::rnorm(ncol(coordinates))))
    groups[order(index)]
  }, integer(n_sites))
  colnames(out) <- paste0("partition", seq_len(repeats))
  out
}
