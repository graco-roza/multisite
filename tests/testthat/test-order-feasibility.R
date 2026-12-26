test_that("the default plan is model independent and preserves descriptive values", {
  sim <- simulate_metacommunity(14, 30, seed = 49)
  env <- data.frame(x = seq_len(14))
  stopper <- function(...) stop("unexpected model computation")
  local_mocked_bindings(msgdum = stopper, .msgdum_fit = stopper, msgdum_fit_position = stopper,
                        .gdum_stream_fit = stopper, msgdum_information = stopper)
  set.seed(91)
  before <- .Random.seed
  out <- zeta_order_information(sim$community, env, order = 2:3, seed = 17)
  expect_identical(before, .Random.seed)
  old <- .zeta_order_information_base(sim$community, env, orders = 2:3, seed = 17)
  for (column in names(old)) expect_equal(out[[column]], old[[column]])
  plan <- summary(out)
  expect_identical(plan$model_fits, 0L)
  # Forty sites form fewer than 15 separate combinations at order three.
  expect_identical(plan$recommended_orders, 2L)
  expect_identical(plan$table$method, c("exact", "exact"))
  expect_equal(plan$table$required_sets, choose(14, 2:3))
  expect_s3_class(plot(out, type = "feasibility"), "ggplot")
  expect_no_error(ggplot2::ggplot_build(plot(out, type = "feasibility")))
  descriptive <- zeta_order_information(sim$community, env, order = 2:3, seed = 17, sampling = FALSE)
  expect_identical(descriptive, old)
  expect_null(attr(zeta_order_information(sim$community, env, order = 2:3, type = "all", seed = 17), "sampling_plan"))
  expect_identical(summary(descriptive), summary(as.data.frame(descriptive)))
  expect_error(plot(descriptive, type = "feasibility"), "sampling plan")
})

test_that("structural absence and negligible variation are distinguished", {
  x <- matrix(rep(c(3, 5, 1), each = 14), 14, 3)
  out <- summary(zeta_order_information(x, order = 2:3, seed = 5))
  expect_true(all(out$table$status == "no_variation"))
  expect_identical(out$max_compositional_order, NA_integer_)
  # One species occupies three sites and the others occupy one each.
  rare <- diag(24)
  rare[2:3, 1] <- 1
  out <- summary(zeta_order_information(rare, order = 2:4, seed = 5, min_information = 0))
  expect_identical(out$table$information, c("informative", "informative", "absent"))
  expect_equal(out$table$sharing_probability[2], 1 / choose(24, 3))
  expect_identical(out$structural_maximum, 3L)
})

test_that("planner estimands and standard errors match the enumerated population", {
  sim <- simulate_metacommunity(18, 25, seed = 3)
  k <- 4L
  settings <- .rep_settings("uniform", .1, .05, .95, 1e-4, Inf, Inf, list())
  settings$projection_seed <- 1L
  ctx <- .rep_context(.conditional_community(sim$community), sim$environment, sim$coordinates)
  exact <- .rep_exact(ctx, k)
  idx <- coverage_enumerate_cpp(18L, k, choose(18, k))
  all <- .rep_values(idx, ctx, exact)
  population <- colMeans(all$values)
  known <- names(exact$mean)[is.finite(exact$mean)]
  expect_equal(population[known], exact$mean[known])
  spread <- sqrt(colMeans(sweep(all$values, 2, population)^2))
  known <- names(exact$sd)[is.finite(exact$sd)]
  expect_equal(spread[known], exact$sd[known])
  expect_equal(mean(all$self), exact$self_moment)
  expect_equal(colMeans(all$groups) / exact$expected_shared, exact$group_share)
  part <- .relative_partition(ctx$q, idx)
  expect_equal(unname(all$values[, "occupancy"]), unname(part[, 2]))
  expect_equal(unname(all$values[, "heterogeneity"]), unname(part[, 3]))
  expect_equal(unname(all$values[, "incidence"]),
               1 - all$shared / rowMeans(matrix(rowSums(ctx$presence)[idx], nrow(idx))))
  # Weighted estimates cover population values at the stated standard error.
  space <- .rep_space(all, rep(1, nrow(idx)), ctx, exact, settings)
  target <- .rep_estimate(.rep_add(.rep_state(space), all, rep(1, nrow(idx)), space))
  z <- vapply(1:60, function(i) {
    s <- .rep_draws(ctx, k, "species", 250L, .rep_seeds(i, 4L))
    e <- .rep_estimate(.rep_add(.rep_state(space), .rep_values(s$idx, ctx, exact), s$weights, space))
    (e$estimate - target$estimate) / sqrt(e$variance / 1000)
  }, target$estimate)
  z <- z[target$uniform_variance > 1e-12, ]
  expect_lt(abs(mean(z)), .15)
  expect_lt(abs(stats::sd(z) - 1), .15)
})

test_that("plans reproduce their combinations and pass to later analyses", {
  sim <- simulate_metacommunity(40, 30, seed = 12)
  info <- zeta_order_information(sim$community, sim$environment, order = 3:4, seed = 12)
  plan <- summary(info)
  expect_true(all(plan$table$feasible))
  expect_true(all(plan$table$composition_error <= .1 & plan$table$joint_error <= .1))
  # Species-informed weights can double the variance.
  model <- vapply(plan$table$method, function(m) msgdum_combinations(2, sampling = if (m == "species") m else "random"), 0)
  expect_equal(plan$table$model_sets, unname(model))
  expect_equal(plan$table$required_sets, 250 * ceiling(pmax(plan$table$representative_sets, model) / 250))
  sets <- zeta_sampling_sets(info, 3)
  # The checked sample is the start of the recommended one.
  checked <- zeta_order_information(sim$community, sim$environment, order = 3:4, seed = 12, min_r2 = NULL)
  minimum <- zeta_sampling_sets(checked, 3)
  expect_equal(nrow(minimum$idx), plan$table$representative_sets[1])
  expect_identical(minimum$idx, sets$idx[seq_len(nrow(minimum$idx)), ])
  over <- summary(zeta_order_information(sim$community, sim$environment, order = 3L, seed = 12,
    max_sets = 3000, min_r2 = .01))
  expect_identical(over$table$status, "resource_limit")
  expect_true(over$table$representative)
  expect_match(over$table$reason, "recommended for models")
  expect_identical(sets, zeta_sampling_sets(info, 3))
  expect_equal(nrow(sets$idx), plan$table$required_sets[1])
  q <- plan$criteria[plan$criteria$order == 3 & plan$criteria$quantity == "mean relative", ]
  support <- zeta_order_support(sim$community, 3)
  y <- 1 - .relative_partition(sim$community / rowSums(sim$community), sets$idx)[, 1]
  expect_lt(abs(stats::weighted.mean(y, sets$weights) - (1 - support$abundance_zeta)),
            q$bound * stats::sd(y) * 1.2)
  fit <- msgdum(sim$community, sim$environment, order = 3, sampling = info)
  expect_identical(fit$settings$sampling, "plan")
  partition <- zeta_partition(sim$community, 3, sampling = info)
  expect_equal(partition$n_sets, nrow(sets$idx))
  expect_no_error(msgdum_cv(fit, folds = 3, seed = 1))
  expect_error(msgdum(sim$community, sim$environment, order = 5, sampling = info), "does not include order 5")
  expect_error(msgdum(sim$community[40:1, ], sim$environment, order = 3, sampling = info), "different community")
  # Seeds depend on the order only, so other orders do not change a plan.
  alone <- zeta_order_information(sim$community, sim$environment, order = 3L, seed = 12)
  expect_identical(zeta_sampling_sets(alone, 3), sets)
})

test_that("limits return explicit unresolved statuses", {
  sim <- simulate_metacommunity(80, 35, seed = 41)
  small <- summary(zeta_order_information(sim$community, sim$environment, order = 3L, max_sets = 1200, seed = 9))
  expect_identical(small$table$status, "resource_limit")
  expect_identical(small$max_representative_order, NA_integer_)
  expect_identical(small$max_compositional_order, 3L)
  expect_match(small$table$reason, "max_sets")
  memory <- summary(zeta_order_information(sim$community, sim$environment, order = 3L, memory_gib = 1e-6, seed = 9))
  expect_identical(memory$table$status, "resource_limit")
  expect_match(memory$table$reason, "memory")
  one_look <- summary(zeta_order_information(sim$community, sim$environment, order = 3L, tolerance = .1, seed = 9,
    methods = "uniform", control = list(max_looks = 1L, reference_sets = 500L)))
  expect_true(one_look$table$status %in% c("representative", "precision_not_reached"))
  expect_error(zeta_order_information(sim$community, control = list(unknown = 1)), "control")
})

test_that("a sampler that misses the population is not accepted", {
  sim <- simulate_metacommunity(60, 30, seed = 8)
  biased <- .rep_draw
  local_mocked_bindings(.rep_draw = function(ctx, k, method, m, seed, alpha = .5) {
    if (method != "uniform") return(biased(ctx, k, method, m, seed, alpha))
    # Uniform draws from half of the sites agree with one another.
    withr::with_seed(seed, list(idx = coverage_reference_cpp(30L, k, m), weights = rep(1, m)))
  })
  out <- summary(zeta_order_information(sim$community, sim$environment, order = 3L, seed = 4, methods = "uniform"))
  expect_identical(out$table$status, "benchmark_mismatch")
  expect_false(out$table$feasible)
})

test_that("automatic orders refine the largest representative order", {
  sim <- simulate_metacommunity(60, 40, seed = 21)
  for (environment in list(NULL, sim$environment)) {
    info <- zeta_order_information(sim$community, environment, seed = 2, max_sets = 20000)
    plan <- summary(info)
    top <- plan$max_representative_order
    expect_true((top + 1L) %in% plan$table$order)
    expect_setequal(unique(info$order), plan$table$order)
    expect_false(is.unsorted(info$order))
  }
})

test_that("plan plots are editable and planning works without an environment", {
  sim <- simulate_metacommunity(40, 30, seed = 12)
  info <- zeta_order_information(sim$community, order = 2:4, seed = 12)
  expect_true(all(is.na(summary(info)$table$environment_error[-1])))
  expect_s3_class(plot(info), "patchwork")
  for (type in c("budget", "efficiency", "representation")) {
    p <- plot(info, type = type)
    expect_s3_class(p, "ggplot")
    expect_no_error(ggplot2::ggplot_build(p))
  }
  expect_output(print(summary(info)), "Largest order worth modelling")
  expect_output(print(summary(info), details = TRUE), "Largest order with representative sampling")
  expect_no_error(summary(zeta_order_information((sim$community > 0) * 1, order = 3L, type = "incidence", seed = 1)))
  expect_no_error(summary(zeta_order_information(sim$community, sim$environment, sim$coordinates, order = 3L, type = "all",
                                                  sampling = TRUE, seed = 1)))
})

test_that("the minimum memory model tracks the fitting representation", {
  env <- matrix(0, 180L, 10L)
  expect_false(.gdum_use_compact(env, 100000L))
  expect_true(.gdum_use_compact(env, 1000000L))
  dense <- .msgdum_feasibility(3L, 100000L, 10L, 180L)
  compact <- .msgdum_feasibility(8L, 1000000L, 10L, 180L)
  expect_identical(dense$design_storage, "dense")
  expect_identical(compact$design_storage, "compact")
  expect_equal(dense$minimum_memory_gib * 1024^3, 100000 * (4 * 3 + 24 + 8 * 41))
  expect_equal(compact$minimum_memory_gib * 1024^3,
               1000000 * (4 * 8 + 24) + 8 * (30 * choose(180, 2) + 10 * 180))
  for (k in c(2L, 3L, 12L, 39L)) {
    limit <- floor(.Machine$integer.max / k)
    expect_true(.msgdum_feasibility(k, limit, 2L, 80L)$index_feasible)
    expect_false(.msgdum_feasibility(k, limit + 1, 2L, 80L)$index_feasible)
  }
})

test_that("orders worth modelling follow sharing and independent groups", {
  withr::with_seed(3, x <- matrix(rbinom(60 * 30, 1, rep(runif(30, .1, .6), each = 60)), 60))
  x[cbind(1:60, sample(30, 60, TRUE))] <- 1
  s <- summary(zeta_order_information(x, order = 2:7, seed = 1))
  d <- s$table
  expect_equal(d$independent_groups, 60 / 2:7)
  expect_identical(d$modelling, d$feasible & d$sharing_probability >= .15 & (d$order == 2 | d$independent_groups >= 15))
  expect_identical(s$max_model_order, max(d$order[d$modelling]))
  expect_true(all(is.na(d$model_limit) == d$modelling))
  expect_match(d$model_limit[d$order == 5], "without a site in common")
  # Removing both limits leaves the feasible orders.
  open <- summary(zeta_order_information(x, order = 2:7, seed = 1, min_sharing = 0, min_groups = 0))
  expect_identical(open$max_model_order, open$max_feasible_order)
  strict <- summary(zeta_order_information(x, order = 2:4, seed = 1, min_sharing = 1, min_groups = 0))
  expect_match(strict$table$model_limit[3], "share a species")
  expect_error(zeta_order_information(x, order = 2, min_sharing = 2), "min_sharing")
})
