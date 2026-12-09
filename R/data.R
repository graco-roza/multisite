#' Fish communities from Amazonian headwater streams
#'
#' Counts of 100 fish taxa at 72 sites in the Acara and Capim basins, with
#' habitat measurements, site coordinates and basin names. The tutorials
#' use these observations to illustrate community analysis without implying
#' that the two selected habitat predictors are a complete ecological model.
#'
#' @format A list with four elements. Row names identify sites and align across tables.
#' - `community`: sites by taxa matrix of individual counts.
#' - `environment`: data frame of organic matter and coarse litter cover (%),
#'   using the original measurements.
#' - `coordinates`: longitude and latitude in decimal degrees (WGS84).
#' - `basin`: named character vector identifying the river basin.
#'
#' @source Soares, B. E., Nakamura, G., Carvalho, F. G., Reis, M. R.,
#'   Lucena, M. D. L., Begot, T. O., Keppeler, F. W., Juen, L. and
#'   Montag, L. F. A. (2026). Data package for: Phylogenetic diversity of
#'   stream fishes reflects habitat variation, while functional diversity
#'   responds to human impacts. Zenodo. \doi{10.5281/zenodo.18828681}.
#'   Distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
#'   The community and coordinates were aligned by site ID. Two habitat
#'   columns were selected and given shorter names. Values were preserved.
#' @examples
#' data(amazon_fish)
#' dim(amazon_fish$community)
"amazon_fish"
