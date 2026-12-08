#' multisite: Multisite Community Ecology
#'
#' Quantify shared composition and species contributions across orders,
#' decompose dissimilarity, and describe each site's local contribution and
#' retention. Additive multisite generalised dissimilarity uniqueness models
#' associate compositional dissimilarity with environmental spread and position.
#'
#' @details Use [zeta_curve()] to compare orders, [ugdm_component_response()] to
#'   partition relative-abundance dissimilarity, [zeta_lczd()] for local
#'   distinctiveness, [ugdm_fit_position()] for additive environmental models,
#'   and [zeta_order_information()] to inspect order-specific support.
#'   Site rows must align across community, environment and coordinate tables.
#' @useDynLib multisite, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom stats rnorm rpois runif rgamma sd var cov cor median quantile plogis qlogis rlnorm
#' @importFrom utils combn
#' @importFrom parallel mclapply
"_PACKAGE"
