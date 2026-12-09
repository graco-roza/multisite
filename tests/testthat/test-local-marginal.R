enumerate_local_loss <- function(community, k, type) {
  q <- if (type == "abundance") community / rowSums(community) else 1 * (community > 0)
  t(vapply(seq_len(nrow(q)), function(i) {
    pieces <- combn(setdiff(seq_len(nrow(q)), i), k - 1L, function(group) {
      minimum <- apply(q[group, , drop = FALSE], 2L, min)
      loss <- pmax(minimum - q[i, ], 0)
      c(sum(loss[q[i, ] == 0]), sum(loss[q[i, ] > 0]))
    })
    rowMeans(pieces)
  }, numeric(2L)))
}

marginal_fixture <- rbind(A = c(2, 0, 2, 0, 0), B = c(2, 2, 0, 0, 0),
                          C = c(1, 2, 1, 0, 0), D = c(0, 2, 1, 1, 0),
                          E = c(2, 1, 1, 0, 0))

test_that("marginal components match explicit enumeration with ties and absences", {
  x <- marginal_fixture
  n <- nrow(x)
  for (type in c("incidence", "abundance")) {
    z <- local_marginal(x, order = 2:n, type = type)
    expect_s3_class(z, "local_marginal")
    expect_identical(z$marginal, z$occupancy + z$heterogeneity)
    expect_true(all(z$marginal >= 0))
    for (k in 2:n) {
      out <- z[z$order == k, ]
      expected <- enumerate_local_loss(x, k, type)
      expect_equal(unname(as.matrix(out[c("occupancy", "heterogeneity")])), expected,
                   tolerance = 1e-10)
      expect_equal(sum(out$contribution), 1)
      expect_equal(out$rank, rank(-out$marginal))
    }
    if (type == "incidence") expect_true(all(z$heterogeneity == 0))
    expect_true(all(vapply(split(z$marginal, z$site), function(values) {
      all(diff(values) <= 1e-10)
    }, logical(1))))
    expect_equal(as.numeric(tapply(z$marginal, z$order, mean)),
                 -diff(zeta_diversity(x, max_order = n, type = type)$zeta), tolerance = 1e-10)
  }
})

test_that("marginal loss agrees with the exact reference-pool difference and pairwise LCZD", {
  x <- marginal_fixture
  pair <- local_marginal(x)
  distinctiveness <- lczd(x)
  expect_equal(pair$marginal, 1 - distinctiveness$expected_shared, tolerance = 1e-10)
  expect_equal(pair$contribution, distinctiveness$LCZD, tolerance = 1e-10)
  for (type in c("incidence", "abundance")) {
    conditional_type <- if (type == "abundance") "relative" else type
    full <- local_marginal(x, order = c(3, 5), type = type)
    for (k in c(3, 5)) {
      prior <- vapply(seq_len(nrow(x)), function(i) {
        zeta_conditional(x[-i, , drop = FALSE], k - 1L, conditional_type)$mean
      }, numeric(1L))
      included <- zeta_conditional(x, k, conditional_type)$site
      expect_equal(full$marginal[full$order == k], unname(prior - included), tolerance = 1e-10)
    }
  }
  q <- x / rowSums(x)
  minimum <- function(z) sum(apply(z, 2L, min))
  without <- vapply(seq_len(nrow(q)), function(i) minimum(q[-i, , drop = FALSE]), numeric(1L))
  expect_equal(local_marginal(x, 5)$marginal, without - minimum(q), tolerance = 1e-10)
  expect_equal(local_marginal(x, 5, "incidence")$marginal, c(1, 1, 0, 1, 0))
})

test_that("zero loss stays zero and orders and site coordinates align", {
  x <- matrix(rep(c(1, 2, 4), each = 3), nrow = 3)
  for (type in c("incidence", "abundance")) {
    zero <- local_marginal(x, order = 2:3, type = type)
    expect_true(all(zero$marginal == 0))
    expect_true(all(is.na(zero$contribution)))
    expect_true(all(is.na(zero$rank)))
    expect_identical(zero$site, rep(1:3, 2))
  }
  xy <- cbind(longitude = -101:-105, latitude = 31:35)
  sites <- local_marginal(marginal_fixture, order = c(5, 2), coordinates = xy, lonlat = TRUE)
  expect_identical(sites$site, rep(rownames(marginal_fixture), 2))
  expect_identical(sites$order, rep(c(5L, 2L), each = 5L))
  expect_equal(sites$x, rep(xy[, 1L], 2))
  expect_equal(sites$y, rep(xy[, 2L], 2))
  expect_true(isTRUE(attr(sites, "lonlat")))
  expect_error(local_marginal(marginal_fixture, order = c(2, 2)), "distinct orders")
  expect_error(local_marginal(marginal_fixture, order = 1), "between 2")
  expect_error(local_marginal(marginal_fixture, order = 6), "between 2")
  expect_error(local_marginal(marginal_fixture, coordinates = xy[-1, ]), "one row per site")
  isolated <- rbind(c(1, 0), c(0, 0))
  expect_equal(local_marginal(isolated, type = "incidence")$marginal, c(0, 1))
  expect_error(local_marginal(isolated), "positive finite site totals")
})

test_that("local plots return ggplots and retain the conditional pairwise baseline", {
  xy <- cbind(1:5, 2:6)
  one <- local_marginal(marginal_fixture, coordinates = xy)
  many <- local_marginal(marginal_fixture, order = 2:4, coordinates = xy)
  expect_s3_class(plot(one), "ggplot")
  expect_s3_class(plot(many), "ggplot")
  for (type in c("profile", "components", "map")) {
    expect_s3_class(plot(one, type = type), "ggplot")
    figure <- plot(many, type = type, sites = c("A", "E"))
    expect_s3_class(figure, "ggplot")
    expect_setequal(as.character(figure$data$site), c("A", "E"))
    expect_warning(ggplot2::ggplot_build(figure), NA)
  }
  expect_error(plot(local_marginal(marginal_fixture), type = "map"), "Supply coordinates")
  isolated <- rbind(A = c(5, 0), B = c(0, 3), C = c(0, 5))
  retention <- local_retention(isolated)
  regular <- plot(retention)
  conditional <- plot(retention, sites = c("A", "B"), conditional = TRUE)
  expect_s3_class(conditional, "ggplot")
  expect_equal(regular$data$shared, as.vector(retention$profile))
  expect_identical(unique(conditional$data$order), 2:3)
  expect_equal(conditional$data$shared[conditional$data$site == "B"], c(1, 0))
  expect_true(all(is.na(conditional$data$shared[conditional$data$site == "A"])))
  expect_warning(ggplot2::ggplot_build(conditional), NA)
  expect_error(plot(local_retention(isolated, max_order = 1), conditional = TRUE), "order two")
})
