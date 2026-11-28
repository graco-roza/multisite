source("docs/experimental/spatiotemporal/phase6_joint_model/scripts/common.R")
# Confirmation panels with fresh seeds. Development of the extended design used seeds 93001-97008 and
# the logit niche only, so directional and unimodal niches are generators the design was not built on.
tasks <- rbind(expand.grid(scenario = c("spatial", "temporal", "joint", "null"), niche = "logit", rep = seq_len(reps), stringsAsFactors = FALSE),
               expand.grid(scenario = "joint", niche = c("directional", "unimodal"), rep = seq_len(reps), stringsAsFactors = FALSE))
ext <- st6_options(curvature = TRUE, lag_by_type = TRUE)
known <- function(p, seed) {
  # Parameters of the extended model itself, with shared observation effects that make rows dependent.
  bs <- st6_basis(p, seq_len(nrow(p$x)))
  cb <- st6_combinations(p, 2, 2000L, seed = seed)
  d <- st6_design(p, cb$idx, bs, curvature = TRUE, lag_by_type = TRUE)
  b <- setNames(rep(0, ncol(d$x)), colnames(d$x))
  b[c("S1:P", "S1:S1", "S1:S2", "S1:S3", "S1:Q", "T1:P", "T1:S1", "T1:S2", "T1:S3", "T1:Q", "time", "pi_temporal", "pi_mixed", "time_mixed")] <-
    c(.15, .5, .3, .7, -.1, -.1, .4, .5, .2, -.08, .3, -.6, .1, -.2)
  .st6_seeded(seed + 7L, {
    u <- rnorm(nrow(p$x), 0, .15)
    mu <- plogis(-.8 + drop(d$x %*% b) + u[cb$idx[, 1]] + u[cb$idx[, 2]]); y <- rbeta(length(mu), 40 * mu, 40 * (1 - mu))
  })
  z <- list(idx = cb$idx, class = cb$class, y = y)
  bind_rows(lapply(c(1e-4, 1e-2), function(l) {
    co <- st6_coefficients(st6_fit(z, d, l)); e <- b * 0; e[names(co)] <- co
    # Net spread curve over the predictor range summarizes three correlated spline coefficients.
    curve <- bind_rows(lapply(bs$vars, function(v) { x <- quantile(p$env[, v], c(.05, .95)); B <- .st6_spline(bs, v, x)$B; s <- paste0(v, ":S", 1:3)
      data.frame(term = paste0(v, ":spread 5-95%"), truth = sum((B[2, ] - B[1, ]) * b[s]), estimate = sum((B[2, ] - B[1, ]) * e[s])) }))
    cbind(lambda = l, bind_rows(list(data.frame(term = names(b), truth = unname(b), estimate = unname(e)), curve)))
  }))
}
res <- run_tasks(nrow(tasks), function(i) {
  k <- tasks[i, ]; key <- data.frame(scenario = k$scenario, niche = k$niche, replicate = k$rep)
  s <- st6_simulate(420000 + k$rep, k$scenario, niche = k$niche)
  p <- st5_input(s$records, incidence = s$incidence, env = s$env)
  compare <- function(scheme, model, class, o, mu, y) bind_rows(lapply(st6_classes, function(cl) {
    u <- class == cl & is.finite(mu)
    if (sum(u) < 10L) return(NULL)
    data.frame(key, scheme, model, class = cl, rows = sum(u), cor = cor(mu[u], o[u]), slope = unname(coef(lm(o[u] ~ mu[u]))[2]), bias = mean(mu[u] - o[u]),
               rmse_truth = sqrt(mean((mu[u] - o[u])^2)), sd_truth = sd(o[u]), rmse_observed = sqrt(mean((mu[u] - y[u])^2)), noise = sqrt(mean((y[u] - o[u])^2)))
  }))
  truth <- imp <- scores <- list()
  for (m in c("spatial", "temporal")) {
    nb <- if (m == "spatial") 4L else 5L
    run <- function(opt, dev) st6_validate(p, 2, method = m, site_blocks = s$blocks, blocks = nb, inner_blocks = 4L, m0 = FALSE, natural = FALSE,
                                           deviations = dev, opt = opt, seed = k$rep)
    v <- list(original = run(st6_options(), FALSE), extended = run(ext, "spread"))
    for (n in names(v)) {
      imp[[length(imp) + 1L]] <- data.frame(key, model = n, st6_importance(v[[n]]))
      scores[[length(scores) + 1L]] <- data.frame(key, design = n, v[[n]]$scores)
    }
    get <- function(vv, which) {
      r <- lapply(vv$folds, function(d) data.frame(class = d$te$z$class, y = d$te$z$y, o = st6_oracle_joint(s, p, d$te$z$idx),
        mu = st6_predict(if (which == "base") st6_fit(d$tr, d$a, d$pen$lambda, d$base) else st6_fit(d$tr, d$a, d$pen_dev), d$te$b)))
      bind_rows(r)
    }
    for (n in c("original", "extended", "extended_deviations")) {
      r <- if (n == "extended_deviations") get(v$extended, "dev") else get(v[[n]], "base")
      truth[[length(truth) + 1L]] <- compare(m, n, r$class, r$o, r$mu, r$y)
    }
  }
  # Whole panel: every observation informs the fit, evaluation uses other combinations.
  cb <- st6_combinations(p, 2, 3000L, seed = k$rep); z <- st6_data(p, cb); bs <- st6_basis(p, seq_len(nrow(p$x)))
  ct <- st6_combinations(p, 2, 1500L, seed = k$rep + 5000L); y <- st6_dissimilarity(p, ct$idx)[, "incidence"]; o <- st6_oracle_joint(s, p, ct$idx)
  for (n in c("original", "extended", "extended_deviations")) {
    ds <- function(i) if (n == "original") st6_design(p, i, bs) else st6_design(p, i, bs, curvature = TRUE, lag_by_type = TRUE, deviations = if (n == "extended") FALSE else "spread")
    truth[[length(truth) + 1L]] <- compare("panel", n, ct$class, o, st6_predict(st6_fit(z, ds(cb$idx), 1e-4), ds(ct$idx)), y)
  }
  imp <- bind_rows(imp)
  list(truth = bind_rows(truth), importance = imp[imp$fold == "pooled", ], scores = bind_rows(scores),
       known = if (k$scenario == "joint" && k$niche == "logit") data.frame(key, known(p, 430000L + k$rep)))
})
collect(res, "recovery_joint")
