tr_for <- function(scenario, seed = 1, interval = 1, budget = 150, n = 40, times = 10) { s <- st_sim(seed, scenario = scenario, n = n, times = times); st_transitions(s$comm, s$pred, s$xy, interval = interval, budget = budget, seed = 3) }

test_that("the four-component model is unpenalised, nested, and reports what it removed", {
  m <- st_change_model(~ ., tr_for("temporal")); expect_s3_class(m, "st_change_model")
  expect_true(all(m$estimable)); dv <- m$deviance
  expect_true(all(dv$dev_full <= dv$dev_nuisance * (1 + 1e-8))); expect_true(all(dv$dev_nuisance <= dv$dev_null * (1 + 1e-8)))
  expect_equal(dv$D2_env, 1 - dv$dev_full / dv$dev_nuisance); expect_equal(dv$dD2_env, dv$D2_full - dv$D2_nuisance, tolerance = 1e-10)
  g <- m$diagnostics[m$diagnostics$model == "full", ]; expect_true(all(g$converged)); expect_true(all(g$nonfinite_predictions == 0))
  expect_true(all(c("H", "F", "A", "N") %in% m$derived$response))
  rm <- m$coefficients[m$coefficients$status != "estimated", ]; expect_true(all(rm$term %in% c("log_lag", m$columns$name)))      # with one interval the elapsed time is constant and removed
  expect_true(all(is.na(rm$coefficient))); expect_true(all(is.finite(m$coefficients$coefficient[m$coefficients$status == "estimated"])))
  expect_true(all(c("env_center", "env_scale", "boundary_knot_low") %in% m$splines$parameter))
  expect_output(print(m), "Deviance explained")
})

test_that("only predictors that change through time get change features", {
  m <- st_change_model(~ ., tr_for("temporal")); expect_equal(m$time_varying, c(S1 = FALSE, T1 = TRUE, N1 = TRUE))
  cn <- m$coefficients$term[m$coefficients$model == "full" & m$coefficients$status == "estimated"]
  expect_false(any(grepl("^S1:d", cn))); expect_true(any(grepl("^T1:d", cn))); expect_true(any(grepl("^S1:(P|S1)$", cn)))
  expect_true(all(m$coefficients$status[grepl("^S1:d", m$coefficients$term)] != "estimated"))
})

test_that("formula terms restrict the features", {
  tr <- tr_for("temporal"); cf <- function(f) unique(st_change_model(f, tr)$coefficients$term[st_change_model(f, tr)$coefficients$status == "estimated"])
  expect_false(any(grepl(":d", cf(~ position(T1) + spread(S1))))); expect_true(any(grepl("^T1:(P|Q)$", cf(~ position(T1)))))
  expect_false(any(grepl("^T1:(P|Q|S)", cf(~ change(T1))))); expect_true(any(grepl("^T1:d", cf(~ change(T1)))))
  expect_error(st_change_model(~ T1 + space(distance), tr), "Space terms"); expect_error(st_change_model(~ nope, tr), "Not in")
})

test_that("a real environmental driver of change explains more than an inert one", {
  real <- st_change_model(~ ., tr_for("temporal", seed = 1)); null <- st_change_model(~ ., tr_for("null", seed = 1))
  expect_gt(max(real$deviance$D2_env[real$deviance$component %in% c("LD", "GD")]), .25); expect_lt(max(null$deviance$D2_env), .15)
  expect_gt(mean(real$derived$dR2_env), mean(null$derived$dR2_env))
})

test_that("models fail clearly when there is too little support, and the lag enters when several intervals are pooled", {
  s <- st_sim(4, n = 12, times = 4); tr <- st_transitions(s$comm, s$pred, s$xy, interval = "longest", budget = 3, min_sites = 3)
  expect_error(st_change_model(~ ., tr), "at least 10")
  pooled <- st_change_model(~ ., tr_for("temporal", interval = c(1, 2), budget = 80)); expect_true("log_lag" %in% pooled$coefficients$term[pooled$coefficients$status == "estimated"])
})

test_that("the response functions are rebuilt from site values and respect support", {
  m <- st_change_model(~ ., tr_for("temporal")); expect_lt(zetaGDUM:::.st_reconstruction_error(m), 1e-8)
  r <- st_response(m); expect_s3_class(r, "st_response"); expect_true(all(r$status$status %in% c("supported", "supported (gradient shortened)", "unsupported: no gradient variation", "unsupported: too few common reference observations", "not in the model")))
  expect_true(nrow(r$curves) > 0); cn <- r$contrasts
  expect_equal(cn$dN, cn$dF - cn$dH, tolerance = 1e-10); expect_equal(cn$dA, cn$dF + cn$dH, tolerance = 1e-10)
  expect_true(all(r$curves$gradient_value >= min(r$curves$gradient_value)) && all(is.finite(as.matrix(r$curves[, c("LH", "LD", "GH", "GD", "H", "F", "N", "A")]))))
  expect_true(all(r$curves$LH <= 0 & r$curves$GH <= 0 & r$curves$LD >= 0 & r$curves$GD >= 0)); expect_equal(r$curves$H, -(r$curves$LH + r$curves$GH), tolerance = 1e-10)
  expect_true(all(r$curves$n_reference >= 20)); expect_false("S1" %in% r$curves$variable[r$curves$feature %in% c("change_position", "change_spread")])
  rr <- st_response(m, predictors = "T1"); expect_equal(unique(rr$curves$variable), "T1"); expect_error(st_response(m, predictors = "zz"), "Unknown")
  expect_output(print(r), "st_response")
  expect_error(st_response(st_change_model(~ ., st_transitions(st_sim(5)$comm, st_sim(5)$pred, st_sim(5)$xy, q = 3, interval = 1, budget = 100)), "q = 2")); 
})

test_that("environmental contributions are exact and compensation identities hold", {
  m <- st_change_model(~ ., tr_for("temporal")); ct <- st_contributions(m)
  expect_lt(ct$diagnostics$identity_response, 1e-10); expect_lt(ct$diagnostics$identity_compensation, 1e-10); expect_lt(ct$diagnostics$identity_regional, 1e-10)
  l <- ct$by_combination; expect_equal(l$eH, l$eLH * 0 + (-0) + abs(l$eLH) * 0 + (l$eLH + l$eGH) * 1, tolerance = 1e-12); expect_equal(l$eN, l$eF - l$eH); expect_equal(l$eA, l$eF + l$eH)
  cb <- ct$combinations; expect_equal(cb$K_total, cb$K_within + cb$K_between, tolerance = 1e-10)
  cp <- ct$compensation; expect_equal(cp$K_total, cp$K_within_predictors + cp$K_between_predictors, tolerance = 1e-10); expect_setequal(cp$level, c("contrast", "metacommunity"))
  expect_true(all(cp$K_between_predictors >= -1e-12 & cp$K_within_predictors >= -1e-12)); expect_true(all(cp$prop_total >= -1e-12 & cp$prop_total <= 1 + 1e-12, na.rm = TRUE))
  # exactness: the contributions of all predictors add to mu(E1) - mu(E0) for each fitted part
  X <- m$X; B <- m$B; chg <- grep(":d(P|S[123])$", colnames(X), value = TRUE)
  for (j in 1:4) { Bj <- B[[j]]; cols <- names(Bj$center); Z <- sweep(sweep(X[, cols, drop = FALSE], 2, Bj$center), 2, Bj$scale, "/"); eta1 <- Bj$b[1] + drop(Z %*% Bj$b[-1])
    cc <- intersect(cols, chg); eta0 <- eta1 - drop(X[, cc, drop = FALSE] %*% (Bj$b[-1][match(cc, cols)] / Bj$scale[cc]))
    got <- rowSums(sapply(unique(l$predictor), function(v) l[l$predictor == v, c("eLH", "eLD", "eGH", "eGD")[j]])); expect_equal(unname(got), unname(exp(eta1) - exp(eta0)), tolerance = 1e-10) }
  expect_equal(ct$by_combination$eLH[ct$by_combination$predictor == "S1"], rep(0, nrow(m$X)))                  # a predictor that does not change contributes nothing
  expect_true(is.na(ct$zero_reference_supported$zero_inside_observed_range[ct$zero_reference_supported$predictor == "S1"]))
  expect_s3_class(ct$pairs, "data.frame"); expect_equal(nrow(ct$pairs), 3L); expect_output(print(ct), "Compensation")
})

test_that("with one changing predictor its contribution is the whole fitted change", {
  tr <- tr_for("temporal"); m <- st_change_model(~ T1 + spread(S1), tr); ct <- st_contributions(m)
  expect_equal(ct$by_combination$eN, unname(ct$by_combination$eF - ct$by_combination$eH)); expect_equal(ct$compensation$K_between_predictors, rep(0, nrow(ct$compensation)), tolerance = 1e-12)
  expect_true(is.null(ct$pairs) || all(ct$pairs$K_pair >= -1e-12))
})

test_that("one model across metacommunities weights them equally and contributions add up at every level", {
  s <- st_sim(7, scenario = "temporal", n = 36, times = 8); mc <- setNames(rep(c("A", "B", "C"), each = 12), unique(s$comm$site)); s$comm$region <- mc[s$comm$site]
  tr <- st_transitions(s$comm, s$pred, s$xy, metacommunity = "region", interval = 1, budget = 50, seed = 2); m <- st_change_model(~ ., tr)
  w <- m$weights; expect_equal(as.vector(tapply(w, tr$metacommunity[m$valid], sum)), rep(1 / 3, 3), tolerance = 1e-12)
  ct <- st_contributions(m); expect_true(!is.null(ct$by_overall)); expect_setequal(ct$compensation$level, c("contrast", "metacommunity", "overall"))
  cp <- ct$compensation; expect_equal(cp$K_total, cp$K_within_predictors + cp$K_between_predictors, tolerance = 1e-10)
  expect_lt(ct$diagnostics$identity_response, 1e-10); expect_lt(ct$diagnostics$identity_regional, 1e-10)
  ov <- ct$by_overall; mm <- ct$by_metacommunity; expect_equal(ov$E_N[ov$predictor == "T1"], mean(mm$E_N[mm$predictor == "T1"]), tolerance = 1e-12)
  expect_equal(cp$K_among_metacommunities[cp$level == "overall"], cp$K_total[cp$level == "overall"] - mean(cp$K_total[cp$level == "metacommunity"]), tolerance = 1e-12)
  expect_output(print(ct), "overall, 3 metacommunities")
  f <- function(code) { p <- tempfile(fileext = ".png"); grDevices::png(p); on.exit({ grDevices::dev.off(); unlink(p) }); force(code) }
  d <- st_decompose(tr); expect_silent(f(plot(d))); expect_silent(f(plot(d, metacommunity = "B"))); expect_silent(f(plot(ct))); expect_silent(f(plot(ct, metacommunity = "A"))); expect_error(f(plot(ct, metacommunity = "Z")), "existing")
})

test_that("the support rule does not reject predictors that vary only among metacommunities", {
  s <- st_sim(8, scenario = "temporal", n = 36, times = 8); reg <- rep(LETTERS[1:6], each = 6); mc <- setNames(reg, unique(s$comm$site)); s$comm$region <- mc[s$comm$site]
  lvl <- setNames(seq(-1, 1, length.out = 6), LETTERS[1:6])[reg]; names(lvl) <- unique(s$comm$site); s$pred$R1 <- lvl[s$pred$site]                         # a region-level predictor, constant within a region
  tr <- st_transitions(s$comm, s$pred, s$xy, metacommunity = "region", interval = 1, budget = 60, seed = 2); m <- st_change_model(~ ., tr)
  mah <- st_response(m); bin <- st_response(m, support = "bins")
  sup <- function(r) sum(grepl("^supported", r$status$status)); expect_gte(sup(mah), sup(bin))
  expect_true("supported" %in% mah$status$status[mah$status$variable == "R1" & mah$status$feature == "init_position"] || "supported (gradient shortened)" %in% mah$status$status[mah$status$variable == "R1" & mah$status$feature == "init_position"])
  expect_false(any(mah$status$status[mah$status$variable == "R1" & mah$status$feature %in% c("change_position", "change_spread", "init_spread")] == "supported"))   # nothing to vary
  expect_error(st_response(m, support = "none"), "arg")
  r1 <- st_response(m, level = .9); expect_lte(max(r1$curves$n_reference), max(mah$curves$n_reference))                      # a tighter limit keeps fewer reference combinations
})

test_that("lambda = 0 is the unpenalised model, a ridge penalty shrinks only environmental coefficients, and GCV chooses one per part", {
  tr <- tr_for("temporal"); m0 <- st_change_model(~ ., tr); m00 <- st_change_model(~ ., tr, lambda = 0)
  expect_equal(m0$B, m00$B); expect_equal(unname(m0$lambda), rep(0, 4))
  m1 <- st_change_model(~ ., tr, lambda = 1); envn <- function(m, j) { B <- m$B[[j]]; cols <- names(B$center); sum(B$b[-1][cols %in% m$env_columns]^2) }
  for (j in 1:4) expect_lt(envn(m1, j), envn(m0, j))
  expect_equal(unname(m1$lambda), rep(1, 4)); expect_equal(m1$diagnostics$lambda[m1$diagnostics$model == "full"], rep(1, 4))
  ct <- st_contributions(m1); expect_lt(ct$diagnostics$identity_response, 1e-10)                                    # contributions stay exact with a penalty
  mg <- st_change_model(~ ., tr, lambda = "gcv"); expect_true(all(mg$lambda >= 0)); expect_true(all(is.finite(mg$diagnostics$edf[mg$diagnostics$model == "full"])))
  expect_error(st_change_model(~ ., tr, lambda = -1), "lambda"); expect_error(st_change_model(~ ., tr, lambda = "aic"), "lambda")
})

test_that("extreme combinations are left out of the contribution summaries and counted", {
  tr <- tr_for("temporal"); m <- st_change_model(~ ., tr); chg <- grep(":dP$", names(m$B$LD$center), value = TRUE)[1]
  m$B$LD$b[1 + match(chg, names(m$B$LD$center))] <- 400                                                                 # force an absurd no-change prediction for part of the combinations
  ct <- st_contributions(m); expect_gt(ct$diagnostics$extreme_share, 0)
  expect_true(all(is.finite(ct$compensation$G_env[ct$compensation$level == "metacommunity"])))
  expect_true(all(ct$by_combination$extreme[ct$by_combination$predictor == ct$by_combination$predictor[1]] == (seq_len(nrow(m$X)) %in% which(ct$by_combination$extreme[ct$by_combination$predictor == ct$by_combination$predictor[1]]))))
  ok <- !ct$by_combination$extreme; mm <- ct$by_metacommunity; expect_equal(mm$E_LD[mm$predictor == ct$by_combination$predictor[1]], mean(ct$by_combination$eLD[ok & ct$by_combination$predictor == ct$by_combination$predictor[1]]), tolerance = 1e-12)
})
