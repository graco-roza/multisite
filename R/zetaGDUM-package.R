#' zetaGDUM: zeta diversity with abundance and multi-site uniqueness models
#'
#' Functions to (i) compute zeta diversity and species weights at any order for
#' presence-absence, abundance and dominance data, (ii) locate the breakpoint of
#' the zeta retention rate, (iii) partition set-wise similarity into turnover and
#' nestedness components, and (iv) fit a multi-site extension of generalised
#' dissimilarity uniqueness models (GDUM) with paired bootstrap importance, and
#' (v) fit the spatiotemporal joint model (`st_combinations()`, `st_model()`,
#' `st_cv()`, `st_bootstrap()`, `st_effects()`, `st_plot()`).
#'
#' @useDynLib zetaGDUM, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom stats rnorm rpois runif rgamma rexp sd var cov cor median quantile plogis qlogis rlnorm ave aggregate kmeans terms setNames as.dist dist predict optim
#' @importFrom utils combn head tail
#' @importFrom graphics par layout plot lines points segments axis abline mtext legend text rect barplot plot.new
#' @importFrom parallel mclapply
"_PACKAGE"
