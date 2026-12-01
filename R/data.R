#' Simulated lake time series for the spatiotemporal functions
#'
#' A simulated monitoring dataset of 40 lakes in southern Finland sampled yearly from 2008 to 2019, with 90 species. It is meant for examples and for learning the
#' workflow, not for inference. Temperature differs among lakes (colder to the north) and warms through time, nutrients differ among lakes and fluctuate, and
#' transparency is a variable that has no effect on the species. Species respond to temperature and nutrients.
#'
#' The three tables are what [st_combinations()] expects: a community table, a table of predictors, and a table of space.
#'
#' @format A list of three data frames:
#' \describe{
#'   \item{community}{One row per lake and year (`site`, `year`), then one column per species (`sp001`, ...) holding the count (0 = absent).}
#'   \item{predictors}{`site`, `year`, `temperature` (deg C), `nutrients` (ug/L) and `transparency` (m), one row per lake and year.}
#'   \item{space}{One row per lake (row names are the lake names) with `lon` and `lat` in decimal degrees.}
#' }
#' @source Simulated; see `data-raw/make_st_example.R`.
#' @examples
#' str(st_example, max.level = 1)
#' cb <- st_combinations(st_example$community, st_example$predictors, st_example$space, time = "year", budget = 100)
#' cb
"st_example"
