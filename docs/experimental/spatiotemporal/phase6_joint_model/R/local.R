# Local temporal turnover is a share of each process plus the retained similarity, so a fractional
# multinomial logit keeps every predicted contribution nonnegative and the total in [0,1].
st6_local_data <- function(p, lag = NULL, draws = 4L, metric = NULL, seed = 20L) {
  r <- st5_responses(p, st5_support(p, "local", lag = lag, budget = Inf), TRUE, draws = draws, seed = seed)
  if (is.null(metric)) metric <- if (is.null(p$a)) "site_temporal_presence" else "site_temporal_abundance"
  st5_extract(r, metric)
}

.st6_multinomial <- function(X, Y, w, lambda) {
  K <- ncol(Y) - 1L
  pen <- c(0, rep(lambda, ncol(X) - 1L))
  # A process absent from training is a structural zero in this working fit.
  on <- colSums(Y * w) > 1e-12
  if (!on[1] || sum(on) < 2L) return(list(on = on, coef = NULL, share = colSums(Y * w), convergence = 0))
  A <- Y[, on, drop = FALSE]; K <- ncol(A) - 1L
  probs <- function(b) { e <- cbind(0, X %*% b); e <- e - do.call(pmax, as.data.frame(e)); e <- exp(e); e / rowSums(e) }
  val <- function(th) {
    b <- matrix(th, ncol(X)); e <- cbind(0, X %*% b); m <- do.call(pmax, as.data.frame(e))
    sum(w * (m + log(rowSums(exp(e - m))) - rowSums(A * e))) + sum(pen * b^2)
  }
  gr <- function(th) { b <- matrix(th, ncol(X)); as.vector(crossprod(X, (probs(b) - A)[, -1, drop = FALSE] * w) + 2 * pen * b) }
  b0 <- matrix(0, ncol(X), K); s <- colSums(A * w); b0[1, ] <- log(s[-1] / s[1])
  f <- optim(as.vector(b0), val, gr, method = "BFGS", control = list(reltol = 1e-11, maxit = 500))
  list(on = on, coef = matrix(f$par, ncol(X), K), convergence = f$convergence)
}

# Phase V local design, with log initial local richness as a conditioning state. Gains and losses are
# shares of a local assemblage whose size is known before the transition.
st6_local_design <- function(p, z, basis, lag_ref = 1) {
  d <- st5_design(p, z, basis, lag_ref)
  a <- do.call(rbind, z$rows$a)[, 1]
  d$x <- cbind(initial_richness = log(pmax(rowSums(p$x[a, , drop = FALSE]), 1)), d$x)
  d$columns <- rbind(data.frame(name = "initial_richness", predictor = "", group = "nuisance"), d$columns)
  d
}

# The ridge of unsigned spline columns is `spline` times the common ridge. Both are tuned.
st6_local_fit <- function(z, design, lambda, spline = 1, columns = colnames(design$x)) {
  i <- .st5_valid(z, design, "coherent")
  phi <- z$phi[i, , drop = FALSE]
  if (any(phi < -1e-9)) stop("Local contributions must be nonnegative for the simplex model.")
  phi <- pmax(phi, 0)
  w <- .st5_weight_response(z, i)
  prep <- .st5_prepare(design$x[i, columns, drop = FALSE], w)
  shrink <- ifelse(names(prep$center) %in% design$columns$name[design$columns$group == "temporal_spread"], 1 / sqrt(spline), 1)
  prep$X[, -1] <- sweep(prep$X[, -1, drop = FALSE], 2, shrink, "*")
  prep$scale <- prep$scale / shrink
  Y <- cbind(pmax(1 - rowSums(phi), 0), phi)
  list(fit = .st6_multinomial(prep$X, Y / rowSums(Y), w, lambda), prep = prep[c("center", "scale", "constant", "rank")],
       process = colnames(phi), lambda = lambda, spline = spline, n = length(i))
}

st6_local_predict <- function(fit, design) {
  a <- design$x[, names(fit$prep$center), drop = FALSE]
  X <- cbind(1, sweep(sweep(a, 2, fit$prep$center), 2, fit$prep$scale, "/"))
  X[design$missing, ] <- NA_real_
  f <- fit$fit
  mu <- matrix(0, nrow(X), length(f$on))
  if (is.null(f$coef)) mu <- matrix(f$share, nrow(X), length(f$on), byrow = TRUE) else {
    e <- cbind(0, X %*% f$coef); e <- exp(e - do.call(pmax, as.data.frame(e)))
    mu[, f$on] <- e / rowSums(e)
  }
  mu[design$missing, ] <- NA_real_
  phi <- mu[, -1, drop = FALSE]; colnames(phi) <- fit$process
  list(phi = phi, endpoint = rowSums(phi))
}

.st6_local_loss <- function(z, pred, i) {
  w <- .st5_weight_response(z, i)
  phi <- pmax(z$phi[i, , drop = FALSE], 0); hat <- pred$phi[i, , drop = FALSE]
  Y <- cbind(pmax(1 - rowSums(phi), 0), phi); M <- cbind(pmax(1 - rowSums(hat), 0), hat)
  se <- colSums((phi - hat)^2 * w)
  ce <- colSums(.st5_ce(phi, hat) * w)
  # Entropy floors make the cross-entropy comparable across processes.
  fl <- colSums(.st5_ce(phi, phi) * w)
  c(setNames(se, paste0("se_", names(se))), setNames(ce, paste0("ce_", names(ce))), setNames(ce - fl, paste0("ex_", names(ce))),
    ce_joint = sum(w * -rowSums(Y * log(pmax(M, 1e-12)))), se_joint = sum(se), se_total = sum(w * (rowSums(phi) - rowSums(hat))^2))
}

st6_local_validate <- function(p, z, method = "temporal", site_blocks = NULL, blocks = 3L,
                               grid = 10^seq(-6, 0), splines = c(1, 30, 1000)) {
  envir <- new.env(parent = environment(st5_validate))
  make <- .st5_fold_data; environment(make) <- envir
  envir$st5_design <- st6_local_design
  data <- function(z, f) make(p, z, f, colnames(p$env), "coherent")
  folds <- st5_folds(z, method, blocks, site_blocks)
  out <- Filter(Negate(is.null), lapply(names(folds), function(n) {
    d <- data(z, folds[[n]])
    if (is.null(d)) return(NULL)
    inner <- Filter(Negate(is.null), lapply(st5_folds(d$tr, method, blocks, site_blocks), function(f) data(d$tr, f)))
    g <- expand.grid(lambda = grid, spline = splines)
    score <- if (length(inner)) vapply(seq_len(nrow(g)), function(h) mean(vapply(inner, function(e)
      .st6_local_loss(e$te, st6_local_predict(st6_local_fit(e$tr, e$a, g$lambda[h], g$spline[h]), e$b), e$j)[["ce_joint"]], 0)), 0)
    best <- if (length(inner)) which.min(score) else which(g$lambda == .01 & g$spline == 30)
    d$lambda <- g$lambda[best]; d$spline <- g$spline[best]
    d$label <- n
    d
  }))
  nuis <- function(d) d$a$columns$name[d$a$columns$group == "nuisance"]
  scores <- bind_lists(lapply(out, function(d) bind_lists(lapply(list(full = colnames(d$a$x), nuisance = nuis(d)), function(cols)
    data.frame(method, fold = d$label, lambda = d$lambda, test = length(d$j),
      t(.st6_local_loss(d$te, st6_local_predict(st6_local_fit(d$tr, d$a, d$lambda, d$spline, cols), d$b), d$j)))), "model")))
  list(folds = out, scores = scores, method = method)
}
bind_lists <- function(x, id = NULL) as.data.frame(data.table::rbindlist(x, fill = TRUE, idcol = id))

st6_local_importance <- function(v, by = "predictor") {
  vars <- sort(setdiff(unique(unlist(lapply(v$folds, function(d) d$a$columns[[by]]))), c("", "nuisance")))
  k <- length(vars); sets <- 0:(2^k - 1L)
  member <- matrix(sapply(seq_len(k) - 1L, function(b) bitwAnd(sets, 2L^b) > 0), length(sets)); size <- rowSums(member)
  L <- lapply(seq_along(sets), function(s) colMeans(do.call(rbind, lapply(v$folds, function(d) {
    cols <- d$a$columns$name[d$a$columns$group == "nuisance" | d$a$columns[[by]] %in% vars[member[s, ]]]
    .st6_local_loss(d$te, st6_local_predict(st6_local_fit(d$tr, d$a, d$lambda, d$spline, cols), d$b), d$j)
  }))))
  L <- do.call(rbind, L)
  V <- 1 - sweep(L, 2, ifelse(L[1, ] > 1e-14, L[1, ], NA), "/")
  psi <- t(vapply(seq_len(k), function(j) { s <- which(!member[, j]); up <- s + 2L^(j - 1L)
    colSums(factorial(size[s]) * factorial(k - size[s] - 1L) / factorial(k) * (V[up, , drop = FALSE] - V[s, , drop = FALSE])) }, numeric(ncol(L))))
  if (max(abs(colSums(psi) - V[nrow(V), ]), na.rm = TRUE) > 1e-9) stop("Local importance additivity failed.")
  data.frame(method = v$method, feature_type = by, feature = rep(vars, ncol(L)), response = rep(colnames(L), each = k),
             importance = as.vector(psi), total_improvement = rep(V[nrow(V), ], each = k))
}

# One transition of the Phase V generator, redrawn from a fixed state, gives the true conditional
# mean contribution of each process. Groups: 1 expansion, 2 contraction, 3 redistribution, 5 neutral.
st6_oracle_step <- function(prev, E0, E1, effect, groups, active) {
  n <- nrow(prev); S <- ncol(prev)
  ev <- matrix(runif(n * S), n); ch <- matrix(runif(n * S), n)
  dx <- E1[, 1] - E0[, 1]; dy <- E1[, 2] - E0[, 2]; x <- prev
  if (1 %in% active) { i <- groups == 1; x[, i] <- prev[, i] | ev[, i] < plogis(-4.65 + effect * (.9 * E0[, 1] + 1.1 * dx)) }
  if (2 %in% active) { i <- groups == 2; x[, i] <- prev[, i] & ev[, i] >= plogis(-4.5 + effect * (.85 * E0[, 2] + dy)) }
  if (3 %in% active) for (j in which(groups == 3)) {
    f <- which(prev[, j]); to <- which(!prev[, j]); r <- min(length(f), length(to))
    m <- if (r) sum(ev[seq_len(r), j] < plogis(-2.4 + effect * sd(E0[, 2]) * .65)) else 0L
    if (m) { x[f[order(ch[f, j])[seq_len(m)]], j] <- FALSE
             x[to[order(ch[to, j] - effect * .12 * dy[to])[seq_len(m)]], j] <- TRUE }
  }
  if (5 %in% active) { i <- groups == 5; x[, i] <- xor(prev[, i], ev[, i] < .012) }
  x
}
st6_oracle_local <- function(sim, effect, transitions, draws = 80L, active = c(1, 2, 3, 5)) {
  n <- nrow(sim$xy); X <- sim$abundance > 0; g <- rep(1:5, length.out = ncol(X))
  bind_lists(lapply(transitions, function(t) {
    i <- (t - 1) * n + seq_len(n); A <- X[i, ]; site <- as.character(seq_len(n))
    s <- replicate(draws, {
      B <- st6_oracle_step(A, sim$env[i, ], sim$env[i + n, ], effect, g, active)
      p <- st5_input(data.frame(site = rep(site, 2), time = rep(0:1, each = n)), incidence = rbind(A, B))
      lo <- st6_local_data(p, draws = 2L)
      lo$phi[match(site, unlist(lo$rows$sites)), ]
    })
    data.frame(site, initial = sim$times[t], apply(s, 1:2, mean))
  }))
}
