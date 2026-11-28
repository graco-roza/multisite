# Folds are defined on observations. Combinations are drawn inside each training or test support.
st6_folds <- function(p, method = c("spatial", "temporal", "forward"), blocks = 4L,
                      site_blocks = NULL, obs = seq_len(nrow(p$x)), smallest = 2L) {
  method <- match.arg(method)
  if (method == "spatial") {
    if (is.null(site_blocks)) stop("Supply named spatial block memberships.")
    b <- site_blocks[p$records$site[obs]]
    if (anyNA(b)) stop("All observed sites need a spatial block.")
    if (length(unique(b)) < 2L) return(list())
    return(lapply(split(obs, b), function(te) list(train = setdiff(obs, te), test = te)))
  }
  time <- p$records$time[obs]
  dates <- sort(unique(time))
  blocks <- min(blocks, floor(length(dates) / smallest))
  if (blocks < 2L) return(list())
  labels <- split(dates, cut(seq_along(dates), blocks, labels = FALSE))
  if (method == "forward") labels <- labels[-1L]
  lapply(labels, function(g) list(train = obs[if (method == "forward") time < min(g) else !time %in% g],
                                  test = obs[time %in% g]))
}

st6_fold_data <- function(p, f, q, metric, predictors, budget, test_budget, seed, opt,
                          bridge = FALSE, deviations = FALSE, classes = st6_classes) {
  comb <- st6_combinations(p, q, budget, classes, obs = f$train, lag = opt$lag, seed = seed)
  if (!nrow(comb$idx)) return(NULL)
  basis <- st6_basis(p, f$train, predictors)
  design <- function(idx) st6_design(p, idx, basis, opt$time_ref, opt$coords, opt$geo, opt$geo_ref, deviations,
                                      curvature = opt$curvature, lag_by_type = opt$lag_by_type)
  test <- function(obs, future = NULL) {
    ct <- st6_combinations(p, q, test_budget, classes, obs = obs, lag = opt$lag, future = future, seed = seed + 1L)
    if (!nrow(ct$idx)) return(NULL)
    z <- st6_data(p, ct, metric)
    b <- design(ct$idx)
    i <- st6_valid(z, b)
    if (!length(i)) NULL else list(z = z, b = b, i = i, counts = ct$counts)
  }
  tr <- st6_data(p, comb, metric)
  a <- design(comb$idx)
  if (length(st6_valid(tr, a)) < 4L) return(NULL)
  out <- list(tr = tr, a = a, basis = basis, counts = comb$counts, te = test(f$test))
  if (bridge) out$bridge <- test(c(f$train, f$test), seq_len(nrow(p$x)) %in% f$test)
  out
}

st6_tune <- function(data, grid, columns = NULL, weighting = "balanced", class = NULL) {
  data <- Filter(function(d) !is.null(d) && !is.null(d$te), data)
  if (!length(data)) return(list(lambda = .01, inner = 0L))
  score <- vapply(grid, function(l) mean(vapply(data, function(d) {
    cols <- if (is.null(columns)) colnames(d$a$x) else columns(d)
    loss <- st6_loss(d$te$z, st6_predict(st6_fit(d$tr, d$a, l, cols, weighting), d$te$b), d$te$i)
    loss$ce[loss$class == "overall"]
  }, 0)), 0)
  list(lambda = grid[which.min(score)], inner = length(data))
}

# Shared options for all validation calls.
st6_options <- function(time_ref = 1, coords = NULL, geo = "euclidean", geo_ref = 1, lag = NULL,
                        curvature = FALSE, lag_by_type = FALSE)
  list(time_ref = time_ref, coords = coords, geo = geo, geo_ref = geo_ref, lag = lag,
       curvature = curvature, lag_by_type = lag_by_type)

# Phase V separate-response designs, evaluated on the rows of their own comparison type.
.st6_m0 <- function(p, z, basis, class, time_ref) {
  if (class == "spatial") {
    d <- st6_design(p, z$idx, basis, time_ref)
    keep <- d$columns$group != "nuisance"
    d$x <- d$x[, keep, drop = FALSE]; d$columns <- d$columns[keep, , drop = FALSE]
    return(d)
  }
  if (ncol(z$idx) != 2L) return(NULL)
  t <- p$records$time
  first <- ifelse(t[z$idx[, 1]] <= t[z$idx[, 2]], z$idx[, 1], z$idx[, 2])
  last <- z$idx[, 1] + z$idx[, 2] - first
  x <- cbind(log_lag = log((t[last] - t[first]) / time_ref))
  columns <- data.frame(name = "log_lag", predictor = "", group = "nuisance")
  outside <- rep(FALSE, length(first))
  for (v in basis$vars) {
    s <- .st6_spline(basis, v, p$env[, v])
    e <- cbind(s$z[first], s$z[last] - s$z[first], abs(s$B[last, , drop = FALSE] - s$B[first, , drop = FALSE]))
    colnames(e) <- paste0(v, c(":P", ":dP", ":T1", ":T2", ":T3"))
    x <- cbind(x, e)
    columns <- rbind(columns, data.frame(name = colnames(e), predictor = v, group = "environment"))
    outside <- outside | s$outside[first] | s$outside[last]
  }
  list(x = x, columns = columns, missing = rowSums(!is.finite(x)) > 0, extrapolation = outside)
}

.st6_restrict <- function(z, class) {
  i <- which(z$class == class)
  z$idx <- z$idx[i, , drop = FALSE]; z$class <- z$class[i]; z$y <- z$y[i]
  z
}

st6_validate <- function(p, q = 2L, metric = "incidence", method = "temporal", site_blocks = NULL,
                         predictors = colnames(p$env), budget = 600L, test_budget = 400L,
                         inner_budget = budget, grid = 10^seq(-6, 2), blocks = 4L, inner_blocks = blocks,
                         opt = st6_options(), m0 = TRUE, natural = TRUE, deviations = FALSE, seed = 1L) {
  folds <- st6_folds(p, method, blocks, site_blocks)
  bridge <- method == "forward"
  out <- lapply(names(folds), function(label) {
    s <- seed + 1000L * as.integer(label)
    f <- folds[[label]]
    d <- st6_fold_data(p, f, q, metric, predictors, budget, test_budget, s, opt, bridge, deviations)
    if (is.null(d) || (is.null(d$te) && is.null(d$bridge))) return(NULL)
    fi <- st6_folds(p, method, inner_blocks, site_blocks, f$train)
    d$inner <- lapply(seq_along(fi), function(j) st6_fold_data(p, fi[[j]], q, metric, predictors,
      inner_budget, test_budget, s + 10L * j, opt, FALSE, deviations))
    d$label <- label
    base_cols <- function(d) d$a$columns$name[d$a$columns$group != "deviation"]
    d$pen <- st6_tune(d$inner, grid, base_cols)
    d$base <- base_cols(d)
    if (!isFALSE(deviations)) d$pen_dev <- st6_tune(d$inner, grid)$lambda
    d
  })
  out <- Filter(Negate(is.null), out)
  if (!length(out)) return(list(folds = out, scores = data.frame(), method = method))
  scores <- lapply(out, function(d) {
    score <- function(fit, model, lambda, target, de = NULL, data = NULL, only = NULL) {
      z <- target$z; b <- target$b; i <- target$i
      if (!is.null(only)) { z <- data$z; b <- de; i <- st6_valid(z, b) }
      if (!length(i)) return(NULL)
      mu <- st6_predict(fit, b)
      l <- st6_loss(z, mu, i)
      if (!is.null(only)) l <- l[l$class == only, ]
      cbind(model, lambda, l, train = fit$n, rank = fit$prep$rank, columns = length(fit$columns),
            extrapolation = mean(b$extrapolation[i]), min_pred = min(mu[i]), max_pred = max(mu[i]),
            inner = d$pen$inner)
    }
    nuisance <- d$a$columns$name[d$a$columns$group == "nuisance"]
    fits <- list(M1 = list(st6_fit(d$tr, d$a, d$pen$lambda, d$base), d$pen$lambda),
                 nuisance = list(st6_fit(d$tr, d$a, d$pen$lambda, nuisance), d$pen$lambda),
                 intercept = list(st6_fit(d$tr, d$a, d$pen$lambda, character()), d$pen$lambda))
    if (natural) {
      l <- st6_tune(d$inner, grid, function(d) d$a$columns$name[d$a$columns$group != "deviation"], "natural")$lambda
      fits$M1_natural <- list(st6_fit(d$tr, d$a, l, d$base, "natural"), l)
    }
    if (!isFALSE(deviations)) fits$M3 <- list(st6_fit(d$tr, d$a, d$pen_dev), d$pen_dev)
    targets <- Filter(Negate(is.null), list(strict = d$te, bridge = d$bridge))
    rows <- lapply(names(targets), function(task) do.call(rbind, lapply(names(fits), function(m)
      cbind(task, score(fits[[m]][[1]], m, fits[[m]][[2]], targets[[task]])))))
    if (m0) for (cl in c("spatial", "temporal")) {
      tr <- .st6_restrict(d$tr, cl)
      if (length(tr$y) < 10L) next
      a <- .st6_m0(p, tr, d$basis, cl, opt$time_ref)
      if (is.null(a) || length(st6_valid(tr, a)) < 10L) next
      inner <- lapply(d$inner, function(e) {
        if (is.null(e) || is.null(e$te)) return(NULL)
        t2 <- .st6_restrict(e$tr, cl); v2 <- .st6_restrict(e$te$z, cl)
        if (length(t2$y) < 10L || !length(v2$y)) return(NULL)
        a2 <- .st6_m0(p, t2, e$basis, cl, opt$time_ref); b2 <- .st6_m0(p, v2, e$basis, cl, opt$time_ref)
        i <- st6_valid(v2, b2)
        if (length(st6_valid(t2, a2)) < 10L || !length(i)) return(NULL)
        list(tr = t2, a = a2, te = list(z = v2, b = b2, i = i))
      })
      pen <- st6_tune(inner, grid)
      fit <- st6_fit(tr, a, pen$lambda)
      for (task in names(targets)) {
        v <- .st6_restrict(targets[[task]]$z, cl)
        if (!length(v$y)) next
        rows[[length(rows) + 1L]] <- cbind(task, score(fit, "M0", pen$lambda, targets[[task]],
          .st6_m0(p, v, d$basis, cl, opt$time_ref), list(z = v), cl))
      }
    }
    data.frame(method, fold = d$label, q, metric, do.call(rbind, rows))
  })
  list(folds = out, scores = do.call(rbind, scores), method = method, q = q, metric = metric)
}

# Exact held-out predictive Shapley attribution, by comparison type, refitting every coalition.
st6_importance <- function(validation, weighting = "balanced", exact_limit = 8L) {
  folds <- validation$folds
  if (!length(folds)) return(data.frame())
  out <- lapply(c("strict", "bridge"), function(task) {
    use <- Filter(function(d) !is.null(if (task == "strict") d$te else d$bridge), folds)
    if (!length(use)) return(NULL)
    vars <- sort(unique(unlist(lapply(use, function(d) d$basis$vars))))
    v <- length(vars)
    if (!v || v > exact_limit) stop("Use between one and eight predictors.")
    sets <- 0:(2^v - 1L)
    member <- sapply(seq_len(v) - 1L, function(b) bitwAnd(sets, 2L^b) > 0)
    member <- matrix(member, length(sets))
    evaluate <- lapply(use, function(d) {
      target <- if (task == "strict") d$te else d$bridge
      nuis <- d$a$columns$name[d$a$columns$group == "nuisance"]
      do.call(rbind, lapply(seq_along(sets), function(s) {
        cols <- c(nuis, d$a$columns$name[d$a$columns$predictor %in% vars[member[s, ]] & d$a$columns$group != "deviation"])
        l <- st6_loss(target$z, st6_predict(st6_fit(d$tr, d$a, d$pen$lambda, cols, weighting), target$b), target$i)
        data.frame(set = s, fold = d$label, class = l$class, ce = l$ce, mse = l$mse)
      }))
    })
    values <- do.call(rbind, evaluate)
    size <- rowSums(member)
    shap <- function(V) vapply(seq_len(v), function(j) {
      s <- which(!member[, j])
      up <- s + 2L^(j - 1L)
      sum(factorial(size[s]) * factorial(v - size[s] - 1L) / factorial(v) * (V[up] - V[s]))
    }, 0)
    one <- function(u, label) do.call(rbind, lapply(unique(u$class), function(cl)
      do.call(rbind, lapply(c("ce", "mse"), function(loss) {
        x <- tapply(u[u$class == cl, loss], u$set[u$class == cl], mean)[as.character(seq_along(sets))]
        V <- 1 - as.vector(x) / x[[1]]
        psi <- shap(V)
        if (abs(sum(psi) - V[length(V)]) > 1e-10) stop("Predictive importance additivity failed.")
        data.frame(task, fold = label, class = cl, loss, feature = vars, importance = psi,
                   total_improvement = V[length(V)])
      }))))
    rbind(do.call(rbind, lapply(split(values, values$fold), function(u) one(u, u$fold[1]))), one(values, "pooled"))
  })
  out <- do.call(rbind, out)
  data.frame(method = validation$method, q = validation$q, metric = validation$metric, out, row.names = NULL)
}
