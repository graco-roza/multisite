#' multisite: Multisite Community Ecology
#'
#' Quantify shared composition and species contributions across orders,
#' decompose dissimilarity, and describe each site's local contribution and
#' retention. Additive multisite generalised dissimilarity uniqueness models
#' associate compositional dissimilarity with environmental spread and position.
#'
#' @details Start with [bci_1985] for tree communities or [epa_lakes] for
#'   community and environmental data. Use [zeta_diversity()] to
#'   compare orders, [zeta_partition()] to partition dissimilarity, [lczd()] for
#'   local distinctiveness, and [msgdum()] and [msgdum_cv()] for environmental
#'   modelling and cross-validation.
#'   Site rows must align across community, environment and coordinate tables.
#' @useDynLib multisite, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom stats rnorm rpois runif rgamma sd var cov cor median quantile plogis qlogis rlnorm
#' @importFrom utils combn
#' @importFrom parallel mclapply
"_PACKAGE"
