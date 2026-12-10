suppressPackageStartupMessages(library(multisite))
for (file in c("data.R", "coverage.R", "models.R")) source(file.path("docs/predictive-benchmark", file))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
root <- args[[1L]]
for (name in c("dune", "southwest", "epa", "ausplots")) {
  x <- benchmark_data(name, if (name == "ausplots") file.path(root, name) else root)
  ix <- 1:15
  p <- t(utils::combn(ix, 2))
  y <- x$community[ix, , drop = FALSE]
  actual <- get_response(y, p, x$type)
  comparator <- if (x$type == "incidence") {
    vegan::vegdist(y, method = "bray", binary = TRUE)
  } else vegan::vegdist(y / rowSums(y), method = "bray")
  stopifnot(isTRUE(all.equal(unname(actual[, "total"]), unname(as.matrix(comparator)[p]),
                            tolerance = 1e-12)))
  if (x$type == "abundance") stopifnot(max(abs(rowSums(actual[, -1L]) - actual[, "total"])) < 1e-12)
  split <- make_splits(nrow(x$community), 1)[[1L]]
  a <- make_recipe(x$environment, split$train)
  changed <- x$environment
  changed[split$validation, ] <- NA_real_
  b <- make_recipe(changed, split$train)
  stopifnot(identical(a$medians, b$medians), identical(a$excluded, b$excluded),
            identical(a$values[split$train, ], b$values[split$train, ]))
  message(name, " alignment, shared response definition, and training-only preprocessing verified")
}
p <- c(.1, .2, .5)
y <- c(.2, .3, .7)
score <- score_predictions(y, p, .4)
stopifnot(all.equal(score$RMSE, sqrt(mean((y - p)^2))),
          all.equal(score$R2, 1 - sum((y - p)^2) / sum((y - .4)^2)),
          all.equal(score$calibration_slope, unname(coef(lm(y ~ p))[[2L]])),
          is.na(score_predictions(y, rep(.4, 3), .4)$pearson))
