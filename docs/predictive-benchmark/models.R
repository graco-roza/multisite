pair_geography <- function(distance, idx) {
  if (is.null(distance)) return(rep(0, nrow(idx)))
  multisite:::meanpair_dist_cpp(unname(distance), idx)
}

gdm_table <- function(x, idx, distance, y = rep(0, nrow(idx))) {
  a <- x[idx[, 1L], , drop = FALSE]
  b <- x[idx[, 2L], , drop = FALSE]
  names(a) <- paste0("s1.", names(x))
  names(b) <- paste0("s2.", names(x))
  # The conventional GDM engine takes Euclidean endpoint distances. These
  # pair-specific endpoints pass it the same great-circle distance used
  # by the other models. Position of synthetic endpoints has no model role.
  data.frame(distance = y, weights = 1, s1.xCoord = 0, s1.yCoord = 0,
    s2.xCoord = distance, s2.yCoord = 0, a, b, row.names = NULL)
}

raw_features <- function(env, idx, geo = NULL) {
  position <- lapply(env, function(x) rowMeans(matrix(x[idx], nrow(idx))))
  spread <- lapply(env, function(x) {
    multisite:::mean_pair_isp_cpp(matrix(x, ncol = 1L), x, idx)[, 1L]
  })
  names(position) <- paste0(names(env), ".position")
  names(spread) <- paste0(names(env), ".spread")
  result <- data.frame(position, spread)
  if (!is.null(geo)) result$geography <- geo
  result
}

native_design <- function(env, idx, distance, reference = NULL) {
  base <- multisite::msgdum_design(env, idx, dist_matrix = distance, ref = reference,
    dist_range = if (!is.null(distance) && is.null(reference)) range(distance[upper.tri(distance)]))
  list(base = base, position = multisite::msgdum_position_design(base, env, "nonlinear"))
}

dev <- function(y, prediction) {
  p <- pmax(1e-12, pmin(1 - 1e-12, prediction))
  2 * sum(-y * log(p) - (1 - y) * log1p(-p))
}

score_predictions <- function(y, p, null) {
  cross_entropy <- dev(y, p)
  null_entropy <- dev(y, null)
  oracle_entropy <- dev(y, y)
  sse <- sum((y - p)^2)
  ss_null <- sum((y - null)^2)
  q <- multisite:::.prediction_diagnostics(y, p)
  slope <- if (is.finite(q$predicted_sd) && q$predicted_sd > 0) stats::cov(y, p) / stats::var(p) else NA_real_
  data.frame(D2 = if (null_entropy - oracle_entropy > 1e-10)
    (null_entropy - cross_entropy) / (null_entropy - oracle_entropy) else NA_real_,
    R2 = if (ss_null > 0) 1 - sse / ss_null else NA_real_,
    RMSE = sqrt(sse / length(y)),
    q, calibration_slope = slope, calibration_intercept = mean(y) - slope * mean(p))
}

fit_tree <- function(method, x, y, control, seed) {
  if (method == "Random forest") {
    return(ranger::ranger(x = x, y = y, num.trees = 250L,
      mtry = max(1L, floor(ncol(x) * control$fraction)), min.node.size = control$node,
      num.threads = 1L, seed = seed, importance = "none", oob.error = FALSE))
  }
  xgboost::xgb.train(params = list(objective = "reg:squarederror", eta = .05,
    max_depth = control$depth, nthread = 1L, seed = seed, subsample = 1),
    data = xgboost::xgb.DMatrix(as.matrix(x), label = y, nthread = 1L),
    nrounds = control$rounds, verbose = 0)
}

predict_tree <- function(fit, x) {
  p <- if (inherits(fit, "ranger")) {
    stats::predict(fit, data = x, num.threads = 1L)$predictions
  } else stats::predict(fit, as.matrix(x))
  pmax(0, pmin(1, p))
}

tune_tree <- function(method, inner, seed) {
  grid <- if (method == "Random forest") {
    list(list(fraction = .33, node = 5L), list(fraction = .7, node = 10L),
         list(fraction = .33, node = 25L))
  } else list(list(depth = 1L, rounds = 200L), list(depth = 3L, rounds = 300L),
              list(depth = 5L, rounds = 400L))
  errors <- vapply(grid, function(control) {
    fit <- fit_tree(method, inner$train, inner$y_train, control, seed)
    mean((inner$y_test - predict_tree(fit, inner$test))^2)
  }, 0.0)
  list(control = grid[[which.min(errors)]], losses = errors)
}

inner_groups_sites <- function(sites, k, seed) {
  withr::with_seed(seed, {
    test <- sort(sample(sites, min(length(sites) - max(k, 4L), max(k, round(.4 * length(sites))))))
    list(training = setdiff(sites, test), validation = test)
  })
}

inner_groups <- function(data, sites, k, size, seed) {
  part <- inner_groups_sites(sites, k, seed)
  stopifnot(!length(intersect(part$training, part$validation)))
  r <- make_recipe(data$environment, part$training)
  prepare <- function(i, seed) {
    ix <- random_groups(length(i), k, size, seed)
    distance <- if (is.null(data$dist)) NULL else pair_geography(data$dist[i, i], ix)
    list(features = raw_features(r$values[i, , drop = FALSE], ix, distance),
         y = get_response(data$community[i, , drop = FALSE], ix, data$type)[, "total"])
  }
  a <- prepare(part$training, seed + 1L)
  b <- prepare(part$validation, seed + 2L)
  list(train = a$features, test = b$features, y_train = a$y, y_test = b$y, sites = part)
}

curve_and_importance <- function(x, pred, observed, seed) {
  initial <- mean((observed - pred(x))^2)
  withr::with_seed(seed, {
    per_predictor <- lapply(names(x), function(name) {
      alternative <- x
      alternative[[name]] <- sample(x[[name]])
      loss <- mean((observed - pred(alternative))^2)
      data.frame(feature = name, delta_mse = loss - initial)
    })
    do.call(rbind, per_predictor)
  })
}

response_curves <- function(x, predicted) {
  # Average fitted predictions in empirical quantile bins. This describes
  # the observed joint support without synthesising unsupported contrasts.
  do.call(rbind, lapply(names(x), function(feature) {
    breaks <- unique(stats::quantile(x[[feature]], seq(0, 1, length.out = 11L)))
    if (length(breaks) < 2L) return(NULL)
    bins <- cut(x[[feature]], breaks, include.lowest = TRUE)
    z <- stats::aggregate(list(gradient = x[[feature]], prediction = predicted),
                          list(bin = bins), mean)
    z$feature <- feature
    z
  }))
}
