chg_fixture <- function() { s <- st_sim(1, scenario = "temporal", n = 40, times = 10); tr <- st_transitions(s$comm, s$pred, s$xy, interval = 1, budget = 100, seed = 3); m <- st_change_model(~ ., tr); list(tr = tr, m = m, d = st_decompose(tr), r = st_response(m), ct = st_contributions(m)) }
with_png <- function(code) { f <- tempfile(fileext = ".png"); grDevices::png(f); on.exit({ grDevices::dev.off(); unlink(f) }); force(code) }

test_that("every plot of the change workflow draws and returns the data it drew", {
  a <- chg_fixture()
  expect_silent(d1 <- with_png(plot(a$d))); expect_equal(nrow(d1), nrow(a$d$contrasts)); expect_true(all(c("time", "H", "F", "N") %in% names(d1)))
  expect_silent(with_png(plot(a$d, parts = TRUE))); expect_silent(with_png(plot(a$d, level = "combinations", time = "initial")))
  expect_silent(with_png(plot(a$d, reference = data.frame(time = a$d$contrasts$initial, value = a$d$contrasts$N, label = "published"))))
  expect_silent(rr <- with_png(plot(a$r))); expect_true(nrow(rr) > 0); expect_silent(with_png(plot(a$r, responses = c("H", "F", "N", "A"), labels = c(T1 = "Temperature"))))
  expect_silent(cc <- with_png(plot(a$ct))); expect_named(cc, c("contributions", "compensation")); expect_silent(with_png(plot(a$ct, which = "contributions"))); expect_silent(with_png(plot(a$ct, which = "compensation")))
  expect_silent(pm <- with_png(plot(a$m))); expect_equal(pm$deviance$component, c("LH", "LD", "GH", "GD"))
  expect_s3_class(a$d, "st_decomposition")
})

test_that("plots refuse what cannot be drawn", {
  a <- chg_fixture(); empty <- a$r; empty$curves <- empty$curves[0, ]
  expect_error(with_png(plot(empty)), "No supported"); expect_error(with_png(plot(a$d, reference = data.frame(x = 1))), "time")
})
