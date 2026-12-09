#' Fish communities from Amazonian headwater streams
#'
#' Counts of 100 fish taxa at 72 sites in the Acara and Capim basins, with
#' habitat measurements, site coordinates and basin names, from an aligned
#' subset of the openly archived study tables.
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

#' Benthic macroinvertebrates in the 2017 National Lakes Assessment
#'
#' Benthic macroinvertebrate counts, lake-water chemistry and sampling locations
#' from 1,077 sites in the conterminous United States. The survey was conducted
#' by the U.S. Environmental Protection Agency (EPA) with state, tribal and
#' other partners. These sites are the shared lake pool used for the principal
#' macroinvertebrate analyses in the multisite manuscript.
#'
#' @format A named list with three tables in matching site order. The row
#'   names of each table are the original site identifiers.
#'   \describe{
#'     \item{`community`}{Numeric matrix of 1,077 sites by 558 taxa. Entries
#'       are counts of individuals. Column labels preserve the manuscript's
#'       taxonomic resolution, which includes several ranks. Zero denotes
#'       no individuals recorded in the sample.}
#'     \item{`environment`}{Data frame with total phosphorus (`TP`), total
#'       nitrogen (`TN`) and chlorophyll-a (`Chla`). All three concentrations
#'       are in micrograms per litre (\eqn{\mu}g/L).}
#'     \item{`coordinates`}{Data frame with `longitude` and `latitude` in
#'       decimal degrees, in that order. Western longitudes are negative.}
#'   }
#'
#' @details The manuscript processing matched the data by site identifier,
#'   kept the first occurrence of duplicated identifiers, treated missing
#'   community cells as zero, and excluded empty samples and sites lacking
#'   complete coordinates or strictly positive concentrations. The primary pool
#'   also required a usable zooplankton sample from the same site. The community
#'   matrix includes only taxa recorded at least once in the retained sites.
#'   The packaged data preserve counts, concentrations and coordinates from
#'   the processed manuscript inputs. Chemistry values are on the original
#'   concentration scale. The models in the tutorials use `log10()` on a copy.
#'   The example data contain no survey weights and are intended for community
#'   comparisons among the retained lakes.
#'
#' @section Licence and redistribution:
#'   The source archive is public under the EPA Data License and Disclaimer.
#'   U.S. EPA data covered by that notice are in the U.S. public domain and
#'   may be redistributed. The package includes only the survey measurements,
#'   site identifiers, taxon labels and coordinates derived from that source.
#'   Credit the EPA and its survey partners and cite the source archive when
#'   redistributing or publishing results.
#'   \url{https://pasteur.epa.gov/license/sciencehub-license.html}
#'
#' @source U.S. Environmental Protection Agency. National Aquatic Resource
#'   Surveys. National Lakes Assessment 2017 Report. Archived Data. Benthic
#'   Count, Water Chemistry/CHLA and Site Information data and metadata.
#'   \doi{10.23719/1529585}.
#'   Download the archive or individual tables from
#'   \url{https://www.epa.gov/national-aquatic-resource-surveys/reports-and-data-national-lakes-assessment-2017}.
#' @examples
#' data(epa_lakes)
#' community <- epa_lakes$community
#' environment <- epa_lakes$environment
#' coordinates <- epa_lakes$coordinates
#' dim(community)
#' summary(environment)
"epa_lakes"
