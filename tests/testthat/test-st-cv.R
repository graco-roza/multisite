mod <- function(scenario = "spatial", seed = 1) { s <- st_sim(seed, scenario = scenario); st_model(~ ., st_combinations(s$comm, s$pred, s$xy, q = 2, budget = 500)) }

test_that("block splits hold out each site exactly once and never share sites between train and test", {
  m <- mod(); sp <- st_split_blocks(m, k = 3); site <- m$combinations$p$records$site
  expect_length(sp, 3L)
  expect_equal(unname(sort(unlist(lapply(sp, `[[`, "test")))), seq_along(site))
  for (s in sp) expect_length(intersect(site[s$train], site[s$test]), 0L)
  b <- setNames(rep(1:2, length.out = length(m$combinations$p$sites)), m$combinations$p$sites)   # user-supplied blocks
  u <- st_split_blocks(m, blocks = b); expect_length(u, 2L); expect_true(all(b[site[u[[1]]$test]] == 1))
  expect_error(st_split_blocks(m, blocks = b[-1]), "block")
})

test_that("year splits partition the years; forward splits train only on earlier years", {
  m <- mod(); time <- m$combinations$p$records$time
  sp <- st_split_years(m, k = 4); expect_equal(unname(sort(unlist(lapply(sp, `[[`, "test")))), seq_along(time))
  for (s in sp) expect_length(intersect(time[s$train], time[s$test]), 0L)
  fw <- st_split_years(m, k = 4, forward = TRUE); expect_length(fw, 3L)
  for (s in fw) expect_true(max(time[s$train]) < min(time[s$test]))
  expect_length(st_split_years(m, k = 100), floor(length(unique(time)) / 2))        # clamped to the available years
})

test_that("cv refits only on training communities: train = test = all reproduces the in-sample R2; test-only splits accepted", {
  m <- mod(); n <- nrow(m$combinations$p$x)
  all <- st_cv(m, list(all = list(train = seq_len(n), test = seq_len(n))))
  expect_equal(setNames(all$r2$r2, all$r2$class)[names(m$r2)], m$r2, tolerance = 1e-8)
  te <- which(m$combinations$p$records$site %in% m$combinations$p$sites[1:10])
  a <- st_cv(m, list(a = te)); b <- st_cv(m, list(a = list(train = setdiff(seq_len(n), te), test = te)))
  expect_equal(a$r2, b$r2)
})

test_that("held-out R2 is positive for a real signal and not for noise", {
  real <- st_cv_blocks(mod("spatial")); expect_gt(real$r2$r2[real$r2$class == "overall"], .05)
  nm <- mod("null"); d <- st_cv_predictor(nm, st_split_blocks(nm, 3)); expect_true(all(d$loss[d$class %in% c("spatial", "mixed")] < .05))   # inert predictors add nothing held out
  yrs <- st_cv_years(mod("temporal")); expect_true(all(c("spatial", "temporal", "mixed", "overall") %in% yrs$r2$class))
  expect_output(print(real), "Cross-validated R2")
})

test_that("dropping a driver lowers held-out R2 more than dropping an inert predictor", {
  m <- mod("spatial"); sp <- st_split_blocks(m, 3)
  d <- st_cv_predictor(m, sp); d <- d[d$class == "spatial", ]; l <- setNames(d$loss, d$dropped)
  expect_gt(l[["S1"]], l[["N1"]]); expect_gt(l[["S1"]], l[["T1"]])
  expect_error(st_cv(m, sp, drop = "nope"), "Unknown group")
  expect_error(st_cv(m, list(list(train = 1:5, test = 6:8))), "enough combinations")
})
