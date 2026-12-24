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
#' Benthic macroinvertebrate counts, lake-water chemistry, lake and watershed
#' predictors and sampling locations from 1,077 sites in the conterminous United States. The survey was conducted
#' by the U.S. Environmental Protection Agency (EPA) with state, tribal and
#' other partners. These sites are the shared lake pool used for the principal
#' macroinvertebrate analyses in the multisite manuscript.
#'
#' @format A named list of three tables in matching site
#'   order. The row names are the original site identifiers.
#'   \describe{
#'     \item{`community`}{Numeric matrix of 1,077 sites by 558 taxa. Entries
#'       are counts of individuals. Column labels preserve the manuscript's
#'       taxonomic resolution, which includes several ranks. Zero denotes
#'       no individuals recorded in the sample.}
#'     \item{`environment`}{Data frame of 23 numeric site predictors and one ecoregion factor on their
#'       original scales. The first three are the manuscript's nutrients;
#'       the rest come from the public NLA 2017 tables. Missing values (`NA`)
#'       mark measurements the EPA tables do not report or report only as
#'       below detection; 1,032 sites are complete.
#'       \describe{
#'         \item{`TP`, `TN`, `Chla`}{Total phosphorus, total nitrogen and
#'           chlorophyll-a (\eqn{\mu}g/L). Complete and strictly positive.}
#'         \item{`pH`}{Laboratory pH (standard units).}
#'         \item{`conductivity`}{Specific conductance (\eqn{\mu}S/cm at 25
#'           degrees Celsius).}
#'         \item{`ANC`}{Acid neutralising capacity (\eqn{\mu}eq/L); can be
#'           negative in acidic lakes.}
#'         \item{`DOC`}{Dissolved organic carbon (mg/L).}
#'         \item{`colour`}{True colour (platinum-cobalt units).}
#'         \item{`turbidity`}{Turbidity (NTU).}
#'         \item{`calcium`, `chloride`, `sulfate`, `silica`}{Dissolved calcium,
#'           chloride, sulfate and silica (mg/L). The missing chloride and
#'           sulfate values, and some of the missing silica values, are
#'           concentrations below detection in dilute lakes of Wisconsin and
#'           Oregon, so leaving those sites out removes the dilute end of the
#'           gradient.}
#'         \item{`lake_area`}{Lake surface area from the NHD polygon (ha).}
#'         \item{`lake_depth`}{Water depth at the index site (m).}
#'         \item{`elevation`}{Lake elevation (m above sea level).}
#'         \item{`watershed_area`}{Watershed area (km\eqn{^2}).}
#'         \item{`agriculture`, `urban`, `forest`, `wetland`}{Percentage of
#'           the watershed in NLCD 2011 cultivated crops and hay/pasture
#'           (classes 81--82), developed land (21--24), deciduous, evergreen
#'           and mixed forest (41--43), and woody and herbaceous wetland
#'           (90, 95).}
#'         \item{`air_temperature`}{PRISM 1981--2010 mean annual air
#'           temperature in the watershed (degrees Celsius).}
#'         \item{`precipitation`}{PRISM 1981--2010 mean annual precipitation
#'           in the watershed (mm).}
#'         \item{`ecoregion`}{Factor of the nine NARS aggregated ecoregions
#'           (`CPL` Coastal Plains, `NAP` Northern Appalachians, `NPL` Northern
#'           Plains, `SAP` Southern Appalachians, `SPL` Southern Plains, `TPL`
#'           Temperate Plains, `UMW` Upper Midwest, `WMT` Western Mountains, `XER`
#'           Xeric).}
#'       }}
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
#'   The public predictors take the first sampling visit, the visit used
#'   for the community and nutrient data, from the EPA water chemistry, site
#'   information, Secchi and landscape metrics tables. The water chemistry
#'   table reproduces the packaged `TP`, `TN` and `Chla` values exactly.
#'   Several predictors are strongly skewed; transform them (for example with
#'   `log10()` or `log1p()`) before modelling, and drop or impute incomplete
#'   sites, since the models require complete numeric predictors. Select
#'   variables explicitly. Ecoregion can be used to group or stratify sites.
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
#'   Count, Water Chemistry/CHLA, Site Information, Secchi and Landscape
#'   Metrics data and metadata.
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
#' complete <- complete.cases(environment)
#' table(epa_lakes$ecoregion[complete])
#' # The tutorials model the three nutrients on a log scale:
#' nutrients <- log10(environment[c("TP", "TN", "Chla")])
"epa_lakes"

#' Barro Colorado Island tree communities in 1985
#'
#' Living trees from the 1985 census of the 50-hectare forest dynamics plot
#' on Barro Colorado Island, Panama. The data cover all 1,250 quadrats
#' of 20 by 20 metres and retain the manuscript's 307 species columns.
#'
#' @format A named list with three elements.
#' \describe{
#'   \item{`community`}{Numeric matrix of 1,250 quadrats by 307 species.
#'     Entries are counts of individual trees. Rows use the manuscript's
#'     quadrat identifiers, and columns use census species codes.}
#'   \item{`coordinates`}{Two-column matrix of quadrat centres in plot-local
#'     metres. `x` is distance from the west edge and `y` from the south edge.
#'     Row names and order match `community`.}
#'   \item{`focal_sites`}{Named vector of the two focal quadrat identifiers
#'     used in the vignette. Q1 has 73 species and Q2 has 28.}
#' }
#' @details The manuscript matrix includes 242,062 living trees with
#'   diameter at breast height of at least 10 mm. The package uses the
#'   existing 1985 tree matrix. Grid coordinates refer to quadrat centres.
#'   The separate habitat classification is available from the
#'   [ForestGEO habitat reference](https://forestgeo.github.io/bciex/reference/bci_habitat.html).
#' @section Licence and attribution:
#' The census data are available under
#' [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/).
#' Cite the original data archive when using these data. The archive asks
#' researchers to inform the lead investigators about resulting papers.
#' @source Condit, R., Pérez, R., Aguilar, S., Lao, S., Foster, R., and
#'   Hubbell, S. P. (2019). *Complete data from the Barro Colorado 50-ha
#'   plot: 423617 trees, 35 years*. Dryad. \doi{10.15146/5xcp-0d46}.
#' @examples
#' data(bci_1985)
#' dim(bci_1985$community)
#' bci_1985$focal_sites
"bci_1985"
