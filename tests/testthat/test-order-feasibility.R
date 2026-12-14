test_that("planning preserves analytical data and real small exact budgets", {
  sim <- simulate_metacommunity(14, 30, seed = 49)
  env <- data.frame(x = seq_len(14))
  local_mocked_bindings(
    msgdum = function(...) stop("unexpected model fit"),
    .msgdum_fit = function(...) stop("unexpected workflow fit"),
    msgdum_fit_position = function(...) stop("unexpected position fit"),
    .gdum_stream_fit = function(...) stop("unexpected streamed fit")
  )
  set.seed(91)
  before <- .Random.seed
  out <- zeta_order_information(sim$comm, env, orders = 2:3, seed = 17)
  expect_identical(before, .Random.seed)
  old <- .zeta_order_information_base(sim$comm, env, orders = 2:3, seed = 17)
  for (column in names(old)) expect_equal(out[[column]], old[[column]])
  plan <- summary(out)
  expect_identical(plan$recommended_orders, 2:3)
  expect_true(all(plan$planning$exact))
  expect_equal(plan$planning$required_sets, choose(14, 2:3))
  expect_equal(vapply(attr(out, "information_diagnostics"), function(x) x$summary$model_fits,
                      integer(1L)), c(`2` = 0L, `3` = 0L))
  expect_s3_class(plot(out, type = "feasibility"), "ggplot")
  expect_equal(ggplot2::ggplot_build(plot(out, type = "feasibility"))$data,
               ggplot2::ggplot_build(plot_order_feasibility(out))$data)
  descriptive <- zeta_order_information(sim$comm, env, orders = 2:3, response = "all", seed = 17)
  expect_identical(descriptive,
    .zeta_order_information_base(sim$comm, env, orders = 2:3, response = "all", seed = 17))
  expect_identical(summary(descriptive), summary(as.data.frame(descriptive)))
  expect_error(plot_order_feasibility(descriptive), "Environmental planning")
})

test_that("constant responses and unsupported or rank-deficient predictors remain distinct", {
  env <- data.frame(x = 1:14)
  x <- matrix(rep(c(3, 5, 1), each = 14), 14, 3)
  no_information <- summary(zeta_order_information(x, env, orders = 2:3, seed = 5))
  expect_true(all(no_information$planning$status == "insufficient_composition"))
  expect_identical(no_information$recommended_orders, integer())
  expect_identical(no_information$max_feasible_order, NA_integer_)

  sim <- simulate_metacommunity(14, 30, seed = 49)
  bad <- summary(zeta_order_information(sim$comm, data.frame(x = rep(1, 14)), orders = 2, seed = 5))
  expect_identical(bad$planning$status, "unsupported_basis")
  expect_identical(bad$max_compositional_order, 2L)
  expect_identical(bad$max_feasible_order, NA_integer_)

  dependent <- suppressWarnings(zeta_order_information(sim$comm,
    cbind(env, duplicate = env$x), orders = 2, seed = 5))
  out <- summary(dependent)
  expect_identical(out$planning$status, "unresolved_rank")
  expect_identical(out$max_feasible_order, NA_integer_)
  expect_true(is.na(attr(dependent, "information_diagnostics")[[1L]]$summary$recommended_sets))
  expect_no_error(ggplot2::ggplot_build(plot_order_feasibility(dependent)))
})

test_that("unresolved pilots and computational exclusions retain compositional evidence", {
  sim <- simulate_metacommunity(80, 35, seed = 41)
  forecast <- function(..., order) {
    budget <- if (order == 2L) 100 else if (order == 3L) NA_real_ else
      floor(.Machine$integer.max / order) + 1
    status <- if (order == 3L) "unresolved_boundary_response" else "extrapolated"
    structure(list(summary = data.frame(condition_number = 1, pilot_agreement = 1,
      extrapolated_sets = budget, recommended_sets = budget, status = status,
      detail = NA_character_)), class = "msgdum_information")
  }
  local_mocked_bindings(msgdum_information = forecast)
  plan <- summary(zeta_order_information(sim$comm, sim$env, orders = c(2L, 3L, 12L),
                                         combinations = 256L, pools = 4L, seed = 9))
  # A wide-range mocked order tests the planner without allocating its forecast.
  expect_identical(plan$planning$status, c("feasible", "unresolved_boundary_response",
                                          "computationally_infeasible"))
  expect_identical(plan$max_compositional_order, 12L)
  expect_identical(plan$max_environmental_order, 12L)
  expect_identical(plan$max_feasible_order, 2L)
  expect_identical(plan$recommended_orders, 2L)
  tiny <- summary(zeta_order_information(sim$comm, sim$env, orders = 2L,
                                         memory_gib = 1e-8, seed = 9))
  expect_identical(tiny$planning$status, "memory_budget_exceeded")
  expect_identical(tiny$recommended_orders, integer())
  expect_identical(tiny$max_compositional_order, 2L)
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
