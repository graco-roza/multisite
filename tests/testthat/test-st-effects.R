fit_boot <- function(scenario = "spatial", B = 12L) { s <- st_sim(1, scenario = scenario); m <- st_model(~ ., st_combinations(s$comm, s$pred, s$xy, q = 2, budget = 400)); list(m = m, b = st_bootstrap(m, B, seed = 2)) }

test_that("bootstrap draws are reproducible, named like the model, and centred near it", {
  f <- fit_boot(B = 30); b2 <- st_bootstrap(f$m, 30, seed = 2); b3 <- st_bootstrap(f$m, 30, seed = 3)
  expect_s3_class(f$b, "st_boot"); expect_equal(f$b$coefficients, b2$coefficients); expect_false(isTRUE(all.equal(f$b$coefficients, b3$coefficients)))
  expect_true(all(vapply(f$b$coefficients, function(x) identical(names(x), names(f$m$coefficients)), TRUE)))
  M <- do.call(rbind, f$b$coefficients); k <- "S1:S1"; expect_lt(abs(median(M[, k]) - f$m$coefficients[[k]]), 3 * sd(M[, k]) + 1e-8)
})

test_that("spread curves start at zero and agree with the design; distance curves are beta * log(1 + d)", {
  f <- fit_boot(); e <- st_effects(f$m); m <- f$m; cb <- m$combinations
  for (v in unique(e$spread$predictor)) {
    s <- e$spread[e$spread$predictor == v & e$spread$draw == 0, ]
    expect_equal(s$value[1], 0, tolerance = 1e-8); expect_equal(s$value[nrow(s)], s$total[1], tolerance = 1e-6)
  }
  d <- .st_design(cb, m$spec, m$fit$basis, seq_len(nrow(cb$idx))); b <- m$coefficients; ref <- m$fit$basis$native; v <- "S1"
  sp <- ref$splines[[match(v, m$fit$basis$vars)]]; bk <- attr(sp, "Boundary.knots")
  z <- pmin(pmax((cb$p$env[, v] - ref$center[[v]]) / ref$scale[[v]], bk[1]), bk[2]); cols <- paste0(v, ":S", 1:3)
  fz <- function(zz) drop(suppressWarnings(predict(sp, zz))[, 1:3] %*% b[cols]); i <- which(!d$missing)[1:60]
  expect_equal(unname(drop(d$x[i, cols] %*% b[cols])), abs(fz(z[cb$idx[i, 1]]) - fz(z[cb$idx[i, 2]])), tolerance = 1e-8)
  dd <- e$distance[e$distance$draw == 0, ]; expect_equal(dd$value, unname(b[["space:space"]]) * log1p(dd$x), tolerance = 1e-10)
  expect_equal(dd$x[1], 0); expect_gt(max(dd$x), 100)       # km
})

test_that("position effects are zero-spread contrasts and carry the sign of the coefficients", {
  f <- fit_boot("temporal"); e <- st_effects(f$m, contrast = 1)
  expect_setequal(paste(e$position$predictor, e$position$position), c(outer(c("S1", "T1", "N1"), c("low", "high"), paste)))
  # direct reconstruction of one contrast through the linear predictor
  basis <- f$m$fit$basis$native; v <- "T1"; b <- f$m$coefficients; q <- 2L
  mk <- function(zz) { env <- matrix(unlist(lapply(f$m$fit$basis$vars, function(w) basis$center[[w]] + if (w == v) zz * basis$scale[[w]] else 0)), 2, length(f$m$fit$basis$vars), byrow = TRUE, dimnames = list(NULL, f$m$fit$basis$vars))
    des <- ugdm_design(env, matrix(1:2, 1), ref = list(environment_basis = basis)); knot <- attr(basis$splines[[match(v, f$m$fit$basis$vars)]], "Boundary.knots")
    b[[paste0(v, ":P")]] * des$Xpos[1, match(v, f$m$fit$basis$vars)] + b[[paste0(v, ":Q")]] * q * min(max(zz, knot[1]), knot[2])^2 }
  expect_equal(unname(e$position$value[e$position$predictor == v & e$position$position == "high" & e$position$draw == 0]), unname(mk(1) - mk(0)), tolerance = 1e-8)
  expect_output(print(e), "Position")
})

test_that("eigenvector spread effects are reported per vector, and models without position have no position panel", {
  s <- st_sim(7); V <- matrix(rnorm(nrow(s$xy) * 3), nrow(s$xy), dimnames = list(rownames(s$xy), NULL))
  cb <- st_combinations(s$comm, s$pred, list(mem = V), "eigenvectors", budget = 100)
  e <- st_effects(st_model(~ spread(S1) + spread(T1) + space(mem), cb)); expect_null(e$position); expect_setequal(e$vectors$term, paste0("mem", 1:3)); expect_null(e$distance)
})

test_that("plots draw every panel, with and without bootstrap draws, and refuse missing panels", {
  f <- fit_boot(); png <- function(code) { p <- tempfile(fileext = ".png"); grDevices::png(p); on.exit({ grDevices::dev.off(); unlink(p) }); force(code) }
  expect_silent(png(st_plot(f$m))); expect_silent(png(st_plot(f$m, boot = f$b))); expect_silent(png(plot(f$m, which = "spread")))
  expect_silent(png(st_plot(f$m, boot = f$b, which = "position", labels = c(S1 = "Site gradient"))))
  r <- png(st_plot(st_effects(f$m, f$b), which = "space")); expect_s3_class(r, "st_effects")
  s <- st_sim(8); m <- st_model(~ spread(S1) + space(none), st_combinations(s$comm, s$pred, s$xy, budget = 80))
  expect_error(png(st_plot(m, which = "position")), "No position")
  expect_error(png(st_plot(f$m, width = c(0, 2))), "width")
})
