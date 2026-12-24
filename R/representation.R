# Model-independent sampling diagnostics for one zeta order.
#
# Every criterion is written as the population mean of a per-set quantity g(S)
# under the uniform law of site sets. A sampler with weights w then has one
# estimator, sum(w g) / sum(w), and one delta-method standard error. This gives
# the same criteria, and a variance forecast, for every sampling method.

.rep_context <- function(community, environment = NULL, coordinates = NULL, lonlat = FALSE,
                         responses = c("relative", "occupancy", "heterogeneity"), strata = NULL) {
  q <- community / rowSums(community)
  n <- nrow(q)
  presence <- (q > 0) * 1L
  env <- if (!is.null(environment)) as.matrix(as.data.frame(environment))
  if (!is.null(env)) {
    if (!is.numeric(env) || nrow(env) != n || any(!is.finite(env)) || !ncol(env))
      stop("Provide a finite numeric environment with matching sites.")
    if (is.null(colnames(env))) colnames(env) <- paste0("V", seq_len(ncol(env)))
    env <- env[, apply(env, 2L, function(v) max(v) > min(v)), drop = FALSE]
    if (ncol(env)) env <- scale(env) else env <- NULL
  }
  distance <- if (!is.null(coordinates)) site_distances(coordinates, lonlat)
  if (!is.null(distance) && max(distance) == 0) distance <- NULL
  if (is.null(strata) && !is.null(env)) {
    score <- if (ncol(env) == 1L) env[, 1L] else stats::prcomp(env)$x[, 1L]
    breaks <- unique(stats::quantile(score, seq(0, 1, .25), names = FALSE))
    strata <- if (length(breaks) > 2L) as.integer(cut(score, breaks, include.lowest = TRUE)) else rep(1L, n)
  }
  sorted <- apply(q, 2L, sort)
  list(q = q, presence = presence, n = n, occupancy = colSums(presence),
       env = env, distance = distance, strata = strata, responses = responses, sorted = sorted,
       spread_moments = if (!is.null(env)) apply(env, 2L, .order_abs_moments),
       spread_mean = if (!is.null(env)) apply(env, 2L, function(v) mean(stats::dist(v))),
       geo_moments = if (!is.null(distance)) {
         edges <- distance[lower.tri(distance)]
         c(mean = mean(edges), .order_edge_moments(mean(edges), sum((edges - mean(edges))^2),
                                                   rowSums(distance), n))
       })
}

# Split species that can still be shared into three groups, from restricted to
# widespread, that each supply about one third of expected shared richness.
.rep_groups <- function(occupancy, probability) {
  out <- integer(length(probability))
  use <- which(probability > 0)
  if (!length(use)) return(out)
  use <- use[order(occupancy[use])]
  cumulative <- cumsum(probability[use]) / sum(probability)
  midpoint <- cumulative - probability[use] / sum(probability) / 2
  out[use] <- pmin(3L, 1L + floor(3 * midpoint))
  out
}

.rep_exact <- function(ctx, k, support = NULL) {
  n <- ctx$n
  if (is.null(support)) support <- zeta_order_support(ctx$q, k)
  probability <- .species_zeta_presence(ctx$presence, k)
  groups <- .rep_groups(ctx$occupancy, probability)
  j <- seq_len(n - k + 1L)
  order_weight <- exp(lchoose(n - j, k - 1L) - lchoose(n, k))
  minima <- ctx$sorted[j, , drop = FALSE]
  shared_mean <- sum(colMeans(ctx$q) * exp(lchoose(ctx$occupancy - 1, k - 1) - lchoose(n - 1, k - 1)),
                     na.rm = TRUE)
  zeta <- support$abundance_zeta
  mean <- c(zeta = support$expected_richness, incidence = NA_real_, relative = 1 - zeta,
            occupancy = 1 - shared_mean, heterogeneity = shared_mean - zeta)
  sd <- c(zeta = sqrt(support$richness_variance), incidence = NA_real_, relative = NA_real_,
          occupancy = NA_real_, heterogeneity = NA_real_)
  richness <- rowSums(ctx$presence)
  if (all(richness == richness[1L])) {
    mean["incidence"] <- 1 - support$expected_richness / richness[1L]
    sd["incidence"] <- sd["zeta"] / richness[1L]
  }
  if (!is.null(ctx$env)) {
    p <- colnames(ctx$env)
    mean[paste0("position:", p)] <- 0
    sd[paste0("position:", p)] <- sqrt((1 - k / n) / k)
    mean[paste0("spread:", p)] <- ctx$spread_mean
    sd[paste0("spread:", p)] <- sqrt(.order_spread_variance(ctx$spread_moments, k, n))
  }
  if (!is.null(ctx$distance)) {
    mean["geographic"] <- ctx$geo_moments[["mean"]]
    sd["geographic"] <- sqrt(.order_spread_variance(matrix(ctx$geo_moments[2:3], 2L,
      dimnames = list(c("square", "overlap"), NULL)), k, n))
  }
  list(mean = mean, sd = sd, groups = groups,
       group_share = vapply(1:3, function(g) sum(probability[groups == g]), numeric(1L)) / sum(probability),
       expected_shared = sum(probability), self_moment = sum(colSums(minima^2 * order_weight)),
       sharing = c(support$sharing_lower, support$sharing_upper))
}

.rep_values <- function(idx, ctx, exact) {
  a <- representation_sets_cpp(ctx$q, exact$groups, idx)
  C <- pmin(1, a[, 6L])
  S <- pmin(1, pmax(C, a[, 7L]))
  values <- cbind(zeta = a[, 1L], incidence = a[, 5L], relative = 1 - C, occupancy = 1 - S,
                  heterogeneity = S - C)
  if (!is.null(ctx$env)) {
    p <- ncol(ctx$env)
    position <- spread <- matrix(0, nrow(idx), p)
    for (j in seq_len(p)) {
      z <- ctx$env[, j]
      position[, j] <- rowMeans(matrix(z[idx], nrow(idx)))
      spread[, j] <- mean_pair_isp_cpp(matrix(z, ncol = 1L), z, idx)[, 1L]
    }
    colnames(position) <- paste0("position:", colnames(ctx$env))
    colnames(spread) <- paste0("spread:", colnames(ctx$env))
    values <- cbind(values, position, spread)
  }
  if (!is.null(ctx$distance)) values <- cbind(values, geographic = meanpair_dist_cpp(ctx$distance, idx))
  list(values = values, groups = a[, 2:4, drop = FALSE], self = a[, 8L], shared = a[, 1L])
}

# Draws are generated in fixed blocks with their own seeds, so a plan can
# regenerate exactly the sets that were checked without storing them.
.rep_block <- 250L

.rep_seeds <- function(seed, blocks) {
  withr::with_seed(seed, sample.int(.Machine$integer.max, blocks),
                   .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion",
                   .rng_sample_kind = "Rejection")
}

.rep_draw <- function(ctx, k, method, m, seed, alpha = .5) {
  withr::with_seed(seed, switch(method,
    uniform = list(idx = coverage_reference_cpp(ctx$n, k, m), weights = rep(1, m)),
    environmental = list(idx = sample_sets_balanced(ctx$n, k, m, "environment", ctx$strata),
                         weights = rep(1, m)),
    species = {
      s <- .sample_sets_mixture(ctx$presence, k, m, alpha)
      list(idx = s$idx, weights = s$sampling_weights)
    }), .rng_kind = "Mersenne-Twister", .rng_normal_kind = "Inversion",
    .rng_sample_kind = "Rejection")
}

.rep_draws <- function(ctx, k, method, m, seeds, alpha = .5) {
  drawn <- lapply(seeds, function(s) .rep_draw(ctx, k, method, m, s, alpha))
  list(idx = do.call(rbind, lapply(drawn, `[[`, "idx")),
       weights = unlist(lapply(drawn, `[[`, "weights"), use.names = FALSE),
       block = rep(seq_along(seeds), each = m))
}

.weighted_quantile <- function(x, w, probs) {
  i <- order(x)
  x[i][pmin(length(x), findInterval(probs * sum(w), cumsum(w[i]), left.open = TRUE) + 1L)]
}

# Fix the scales, projections, grids and joint cells from an independent pool.
.rep_space <- function(reference, weights, ctx, exact, settings) {
  v <- reference$values
  w <- weights / sum(weights)
  m <- colSums(v * w)
  s <- sqrt(pmax(0, colSums(sweep(v, 2L, m)^2 * w)))
  known_mean <- is.finite(exact$mean[colnames(v)])
  known_sd <- is.finite(exact$sd[colnames(v)])
  center <- ifelse(known_mean, exact$mean[colnames(v)], m)
  scale <- ifelse(known_sd, exact$sd[colnames(v)], s)
  names(center) <- names(scale) <- names(known_mean) <- names(known_sd) <- colnames(v)
  is_env <- grepl("^(position|spread):|^geographic$", colnames(v))
  # Components far smaller than the total at the same order are not targets.
  floor <- sqrt(settings$min_information) * max(scale[ctx$responses], 0)
  active <- scale > 1e-12 & (is_env | colnames(v) == "zeta" |
    (colnames(v) %in% ctx$responses & scale >= floor))
  y <- setdiff(colnames(v)[active & !is_env], "zeta")
  e <- colnames(v)[active & is_env]
  z <- sweep(sweep(v, 2L, center), 2L, scale, "/")
  blocks <- list(y, e)[lengths(list(y, e)) > 0L]
  joint <- unlist(blocks)
  directions <- if (length(joint) > 1L) {
    d <- withr::with_seed(settings$projection_seed,
      matrix(stats::rnorm(length(joint) * settings$projections), length(joint)))
    d <- d / rep(sqrt(rep(lengths(blocks), lengths(blocks))), ncol(d))
    rownames(d) <- joint
    d
  }
  # Rounding keeps atoms intact when sites are listed in another order.
  columns <- round(cbind(z[, active, drop = FALSE], if (!is.null(directions)) z[, joint, drop = FALSE] %*% directions), 9L)
  grids <- lapply(seq_len(ncol(columns)), function(j) {
    unique(.weighted_quantile(columns[, j], w, seq(.005, .995, length.out = 100L)))
  })
  primary <- if (length(y)) y[1L]
  shared <- reference$shared > 0
  cuts <- if (!is.null(primary) && any(shared)) {
    unique(.weighted_quantile(v[shared, primary], w[shared], c(1/3, 2/3)))
  } else numeric()
  quartiles <- lapply(e, function(j) unique(.weighted_quantile(v[, j], w, c(.25, .5, .75))))
  names(quartiles) <- e
  space <- list(center = center, scale = scale, known_mean = known_mean, known_sd = known_sd,
    active = active, y = y, e = e, joint = joint, directions = directions, grids = grids,
    primary = primary, cuts = cuts, quartiles = quartiles, exact = exact)
  space$quantities <- .rep_quantities(space, exact)
  space
}

.rep_quantities <- function(space, exact) {
  a <- names(space$active)[space$active]
  known <- function(x) ifelse(x, 0, NA_real_)
  rows <- list(
    data.frame(quantity = paste0("mean ", a), kind = "mean", target = known(space$known_mean[a])),
    data.frame(quantity = paste0("sd ", a), kind = "sd",
               target = known(space$known_mean[a] & space$known_sd[a])))
  if (exact$expected_shared > 0) rows <- c(rows, list(
    data.frame(quantity = paste("species", c("restricted", "intermediate", "widespread")),
               kind = "species", target = exact$group_share)[exact$group_share > 0, ],
    if (any(space$y %in% c("relative", "occupancy", "heterogeneity")) && exact$self_moment > 0)
      data.frame(quantity = "squared species minima", kind = "species", target = .5)))
  if (length(space$y) && length(space$e)) rows <- c(rows, list(data.frame(
    quantity = as.vector(outer(space$y, space$e, paste, sep = " x ")), kind = "joint", target = NA_real_)))
  out <- do.call(rbind, rows)
  out$domain <- ifelse(out$kind == "joint", "joint",
    ifelse(grepl("(position|spread):|geographic", out$quantity), "environment", "composition"))
  rownames(out) <- NULL
  out
}

.rep_columns <- function(batch, space) {
  a <- names(space$active)[space$active]
  z <- sweep(sweep(batch$values[, a, drop = FALSE], 2L, space$center[a]), 2L, space$scale[a], "/")
  g <- list(z, (z^2 - 1) / 2)
  exact <- space$exact
  if (exact$expected_shared > 0) {
    g <- c(g, list(batch$groups[, exact$group_share > 0, drop = FALSE] / exact$expected_shared))
    if ("squared species minima" %in% space$quantities$quantity)
      g <- c(g, list(batch$self / exact$self_moment / 2))
  }
  if (length(space$y) && length(space$e)) {
    g <- c(g, lapply(space$e, function(j) z[, space$y, drop = FALSE] * z[, j]))
  }
  list(g = do.call(cbind, g),
       cdf = round(cbind(z, if (!is.null(space$directions)) z[, space$joint, drop = FALSE] %*% space$directions), 9L))
}

.rep_cells <- function(batch, space) {
  if (is.null(space$primary)) return(NULL)
  shared <- batch$shared > 0
  row <- ifelse(shared, 2L + findInterval(batch$values[, space$primary], space$cuts), 1L)
  axes <- if (length(space$e)) lapply(space$e, function(j) {
    findInterval(batch$values[, j], space$quartiles[[j]])
  }) else list(rep(0L, length(row)))
  vapply(seq_along(axes), function(j) 16L * (j - 1L) + 4L * (row - 1L) + axes[[j]] + 1L, numeric(length(row)))
}

.rep_state <- function(space) {
  Q <- nrow(space$quantities)
  list(W = 0, W2 = 0, m = 0, g = numeric(Q), g2 = numeric(Q), h = numeric(Q), h2 = numeric(Q),
       cdf = lapply(space$grids, function(x) matrix(0, length(x) + 1L, 2L)),
       cells = matrix(0, 16L * max(1L, length(space$e)), 2L),
       share = c(0, 0), blocks = list())
}

.rep_add <- function(state, batch, w, space, block = NULL) {
  if (length(w) == 1L) batch$values <- matrix(batch$values, 1L, dimnames = list(NULL, colnames(batch$values)))
  x <- .rep_columns(batch, space)
  g <- unname(x$g)
  state$W <- state$W + sum(w)
  state$W2 <- state$W2 + sum(w^2)
  state$m <- state$m + length(w)
  state$g <- state$g + colSums(w * g)
  state$g2 <- state$g2 + colSums(w * g^2)
  state$h <- state$h + colSums(w^2 * g)
  state$h2 <- state$h2 + colSums(w^2 * g^2)
  for (j in seq_along(space$grids)) {
    bin <- findInterval(x$cdf[, j], space$grids[[j]], left.open = TRUE) + 1L
    s <- rowsum(cbind(w, w^2), bin)
    i <- as.integer(rownames(s))
    state$cdf[[j]][i, ] <- state$cdf[[j]][i, ] + s
  }
  cells <- .rep_cells(batch, space)
  if (!is.null(cells)) {
    s <- rowsum(cbind(rep(w, ncol(cells)), rep(w^2, ncol(cells))), as.vector(cells))
    i <- as.integer(rownames(s))
    state$cells[i, ] <- state$cells[i, ] + s
  }
  shared <- batch$shared > 0
  state$share <- state$share + c(sum(w[shared]), sum(w[shared]^2))
  # Independent blocks provide a second, pool-based estimate of uncertainty.
  if (!is.null(block)) state$blocks[[length(state$blocks) + 1L]] <-
    rowsum(w * g, block) / as.vector(rowsum(w, block))
  state
}

.rep_estimate <- function(state) {
  est <- state$g / state$W
  cdf <- lapply(state$cdf, function(x) {
    F <- cumsum(x[-nrow(x), 1L]) / state$W
    A <- cumsum(x[-nrow(x), 2L])
    list(F = F, variance = ((1 - 2 * F) * A + F^2 * state$W2) / state$W^2)
  })
  peak <- vapply(cdf, function(x) if (length(x$F)) max(x$variance) else 0, numeric(1L))
  list(estimate = est,
       # Per-draw variances under the sampler used and under uniform sampling.
       variance = pmax(0, state$h2 - 2 * est * state$h + est^2 * state$W2) / state$W^2 * state$m,
       uniform_variance = pmax(0, state$g2 / state$W - est^2),
       cdf = lapply(cdf, `[[`, "F"),
       cdf_draws = pmin(state$m, .25 / pmax(peak, 1e-300)),
       cell_probability = state$cells[, 1L] / state$W,
       cell_draws = ifelse(state$cells[, 2L] > 0, state$cells[, 1L]^2 / state$cells[, 2L], 0),
       sharing = state$share[1L] / state$W,
       sharing_draws = if (state$share[2L] > 0) state$share[1L]^2 / state$share[2L] else 0,
       ess = state$W^2 / state$W2)
}

# Simultaneous critical values at look j. The error probability spent over
# looks, delta / (j (j + 1)), sums to delta however often criteria are checked.
.rep_critical <- function(look, quantities, distributions, confidence) {
  delta <- (1 - confidence) / (look * (look + 1))
  list(z = stats::qnorm(delta / 2 / (2 * quantities), lower.tail = FALSE),
       ks = sqrt(log(2 * distributions / (delta / 2)) / 2))
}

# Draw count whose expected effective count leaves `need` at a three-SD margin.
.rep_count <- function(need) ((3 + sqrt(9 + 4 * need)) / 2)^2

.rep_supported <- function(ref, space, settings) {
  if (is.null(space$primary)) return(logical(length(ref$cell_probability)))
  sharing_cell <- rep(rep(c(FALSE, TRUE, TRUE, TRUE), each = 4L), length.out = length(ref$cell_probability))
  p <- ref$cell_probability
  # Conditioning on sharing keeps rare sharing events in scope.
  supported <- p >= settings$cell_support |
    (sharing_cell & ref$sharing > 0 & p / max(ref$sharing, 1e-300) >= .05)
  supported & ref$cell_draws >= settings$min_cell
}

.rep_forecast <- function(ref, space, settings, method, reference_draws) {
  crit <- .rep_critical(1L, nrow(space$quantities), length(space$grids), settings$confidence)
  v <- if (method == "species") ref$variance else ref$uniform_variance
  moments <- crit$z^2 * v / settings$tolerance^2
  efficiency <- if (method == "species") min(1, ref$cdf_draws / reference_draws) else 1
  distribution <- (crit$ks / settings$distribution_tolerance)^2 / efficiency
  rate <- function(draws, p) if (method == "species") draws / reference_draws else p
  supported <- .rep_supported(ref, space, settings)
  cells <- if (any(supported)) {
    .rep_count(settings$min_cell) / min(rate(ref$cell_draws, ref$cell_probability)[supported])
  } else 0
  events <- if (ref$sharing > 0) .rep_count(settings$min_event) / rate(ref$sharing_draws, ref$sharing) else 0
  need <- c(mean = max(moments[space$quantities$kind == "mean"], 0),
            sd = max(moments[space$quantities$kind == "sd"], 0),
            species = max(moments[space$quantities$kind == "species"], 0),
            joint = max(moments[space$quantities$kind == "joint"], 0),
            distribution = distribution, joint_cells = cells, sharing_events = events)
  list(draws = max(need), limiting = names(need)[which.max(need)], need = need)
}

.rep_check <- function(state, ref, space, settings, look, inflation = 1) {
  est <- .rep_estimate(state)
  est$variance <- est$variance * inflation
  crit <- .rep_critical(look, nrow(space$quantities), length(space$grids), settings$confidence)
  q <- space$quantities
  se <- sqrt(est$variance / state$m)
  q$estimate <- est$estimate
  q$bound <- crit$z * se
  q$error <- abs(est$estimate - q$target)
  q$reference_error <- abs(est$estimate - ref$estimate)
  q$passed <- q$bound <= settings$tolerance & (is.na(q$error) | q$error <= settings$tolerance)
  # An analytical miss far outside sampling error signals a biased or
  # insufficiently covered population, which more draws need not repair.
  q$mismatch <- !is.na(q$error) & q$error > pmax(settings$tolerance, 1.5 * q$bound)
  ks_bound <- crit$ks / sqrt(min(est$cdf_draws))
  distance <- max(0, mapply(function(a, b) if (length(a)) max(abs(a - b)) else 0, est$cdf, ref$cdf))
  ref_bound <- crit$ks / sqrt(min(ref$cdf_draws))
  supported <- .rep_supported(ref, space, settings)
  cells <- if (any(supported)) mean(est$cell_draws[supported] >= settings$min_cell) else NA_real_
  sharing_required <- space$exact$expected_shared > 0
  tests <- c(
    composition = all(q$passed[q$domain == "composition"]),
    environment = if (any(q$domain == "environment")) all(q$passed[q$domain == "environment"]) else NA,
    joint = if (any(q$domain == "joint")) all(q$passed[q$domain == "joint"]) else NA,
    distribution = ks_bound <= settings$distribution_tolerance,
    reference = distance <= settings$distribution_tolerance + ref_bound,
    joint_cells = if (is.na(cells)) NA else cells == 1,
    sharing_events = if (sharing_required) est$sharing_draws >= settings$min_event else NA)
  worst <- function(domain) {
    i <- q$domain == domain
    if (any(i)) max(q$bound[i], q$error[i], na.rm = TRUE) else NA_real_
  }
  list(passed = all(tests, na.rm = TRUE), mismatch = any(q$mismatch) || !tests[["reference"]],
    tests = tests, quantities = q,
    row = data.frame(look = look, draws = state$m, effective_draws = est$ess,
      composition_error = worst("composition"), environment_error = worst("environment"),
      joint_error = worst("joint"), distribution_bound = ks_bound, reference_distance = distance,
      joint_cells = cells, sharing_draws = est$sharing_draws, sharing_probability = est$sharing,
      passed = all(tests, na.rm = TRUE)))
}

.rep_enumerate_variance <- function(ctx, k, exact, total, block = 20000L) {
  idx <- coverage_enumerate_cpp(ctx$n, k, total)
  first <- seq.int(1L, total, by = block)
  v <- do.call(rbind, lapply(first, function(i) {
    .rep_values(idx[seq.int(i, min(total, i + block - 1L)), , drop = FALSE], ctx, exact)$values[, 1:5, drop = FALSE]
  }))
  colMeans(sweep(v, 2L, colMeans(v))^2)
}

# Independent pool used to fix targets and forecast budgets. It mixes uniform
# draws with draws conditioned on sharing, so rare sharing is always observed.
.rep_reference <- function(ctx, k, exact, settings, seed) {
  s <- .rep_draw(ctx, k, "species", settings$reference_sets, seed)
  batch <- .rep_values(s$idx, ctx, exact)
  space <- .rep_space(batch, s$weights, ctx, exact, settings)
  state <- .rep_add(.rep_state(space), batch, s$weights, space)
  w <- s$weights / sum(s$weights)
  v <- batch$values[, 1:5, drop = FALSE]
  m <- colSums(v * w)
  variance <- colSums(sweep(v, 2L, m)^2 * w)
  influence <- sweep(sweep(v, 2L, m)^2, 2L, variance)
  list(space = space, estimate = .rep_estimate(state), draws = settings$reference_sets,
       variance = variance, variance_se = sqrt(colSums((w * influence)^2)))
}

# Variance of balanced draws relative to independent uniform draws, from
# independent cycles. Unit weights are valid because rows are marginally uniform.
.rep_environmental_ratio <- function(ctx, k, space, seed, cycles = 40L) {
  size <- ctx$n %/% k
  if (is.null(ctx$env) || size < 2L || length(unique(ctx$strata)) < 2L) return(NULL)
  size <- min(size, .rep_block)
  seeds <- .rep_seeds(seed, cycles)
  state <- .rep_state(space)
  s <- .rep_draws(ctx, k, "environmental", size, seeds)
  state <- .rep_add(state, .rep_values(s$idx, ctx, space$exact), s$weights, space, s$block)
  between <- apply(do.call(rbind, state$blocks), 2L, stats::var) * size
  within <- .rep_estimate(state)$uniform_variance
  ratio <- between / within
  ratio[!is.finite(ratio)] <- 1
  # Forecasts and checks use a one-sided 95% upper limit for each ratio.
  list(ratio = ratio, upper = ratio * (cycles - 1) / stats::qchisq(.05, cycles - 1))
}

.rep_run <- function(ctx, k, method, start, limit, ref, settings, seed, inflation = 1) {
  space <- ref$space
  state <- .rep_state(space)
  history <- list()
  target <- start
  look <- 0L
  mismatches <- 0L
  repeat {
    blocks <- ceiling(target / .rep_block)
    seeds <- .rep_seeds(seed, blocks)
    new <- seeds[seq.int(state$m / .rep_block + 1, blocks)]
    for (group in split(new, ceiling(seq_along(new) / 40))) {
      s <- .rep_draws(ctx, k, method, .rep_block, group, settings$alpha)
      state <- .rep_add(state, .rep_values(s$idx, ctx, space$exact), s$weights, space, s$block)
    }
    look <- look + 1L
    check <- .rep_check(state, ref$estimate, space, settings, look, inflation)
    history[[look]] <- check$row
    if (check$passed) { status <- "representative"; break }
    mismatches <- if (check$mismatch) mismatches + 1L else 0L
    if (mismatches >= 3L) { status <- "benchmark_mismatch"; break }
    if (look >= settings$max_looks) { status <- "precision_not_reached"; break }
    # Move to the next forecast, by at least half and at most fourfold.
    crit <- .rep_critical(look + 1L, nrow(space$quantities), length(space$grids), settings$confidence)
    est <- .rep_estimate(state)
    need <- max(1.1 * crit$z^2 * est$variance * inflation / settings$tolerance^2,
      1.05 * state$m * (crit$ks / sqrt(min(est$cdf_draws)) / settings$distribution_tolerance)^2)
    target <- .rep_block * ceiling(min(max(1.5 * state$m, need), 4 * state$m) / .rep_block)
    if (target > limit) { status <- "resource_limit"; break }
  }
  b <- do.call(rbind, state$blocks)
  between <- if (nrow(b) > 1L) {
    expected <- .rep_estimate(state)$variance / .rep_block
    stats::median((apply(b, 2L, stats::var) / expected)[expected > 0])
  } else NA_real_
  list(status = status, draws = state$m, history = do.call(rbind, history),
       quantities = check$quantities, tests = check$tests, block_ratio = between,
       pools = nrow(b), needed = target)
}
