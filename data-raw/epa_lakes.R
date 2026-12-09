# Package the manuscript's primary EPA macroinvertebrate pool from its
# processed workbooks. Run from the package root with readxl installed.
# Rscript data-raw/epa_lakes.R /path/to/LUSBM_2.xlsx /path/to/LUSZP_2.xlsx [nla_dir]
# The optional nla_dir caches the public NLA 2017 tables listed in nla_files;
# missing files are downloaded from the EPA there (default: a temporary folder).
# Source workflow: d76c69b:docs/fig6_eutrophication/01_prep.R and
# 181b48b:docs/final_empirical_analysis/00_data.R.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 2:3) stop("Supply the processed LUSBM_2 and LUSZP_2 workbooks.")

read_pool <- function(path) {
  taxa <- readxl::read_excel(path, "species")
  chemistry <- readxl::read_excel(path, "environment")
  location <- readxl::read_excel(path, "coordinates")
  id <- as.character(taxa[[1L]])
  stopifnot(!anyDuplicated(chemistry[[1L]]), !anyDuplicated(location[[1L]]))
  counts <- as.matrix(taxa[-1L])
  storage.mode(counts) <- "double"
  counts[is.na(counts)] <- 0
  rownames(counts) <- id
  environment <- as.data.frame(chemistry[match(id, chemistry[[1L]]), c("TP", "TN", "Chla")])
  coordinates <- as.data.frame(location[match(id, location[[1L]]), c("X", "Y")])
  names(coordinates) <- c("longitude", "latitude")
  keep <- complete.cases(environment, coordinates) &
    environment$TP > 0 & environment$TN > 0 & environment$Chla > 0 &
    rowSums(counts) > 0 & !duplicated(id)
  environment <- environment[keep, , drop = FALSE]
  coordinates <- coordinates[keep, , drop = FALSE]
  rownames(environment) <- rownames(coordinates) <- id[keep]
  list(community = counts[keep, , drop = FALSE], environment = environment,
       coordinates = coordinates)
}

benthos <- read_pool(args[1L])
zooplankton <- read_pool(args[2L])
ids <- intersect(rownames(benthos$community), rownames(zooplankton$community))
community <- benthos$community[ids, , drop = FALSE]
community <- community[, colSums(community > 0) > 0, drop = FALSE]
environment <- benthos$environment[ids, , drop = FALSE]
coordinates <- benthos$coordinates[ids, , drop = FALSE]
stopifnot(identical(dim(community), c(1077L, 558L)),
          identical(environment, zooplankton$environment[ids, , drop = FALSE]),
          identical(coordinates, zooplankton$coordinates[ids, , drop = FALSE]))
# Additional predictors from the public NLA 2017 tables. All values come from
# the first sampling visit, the visit used for the community and nutrient data.
nla_files <- c(
  chemistry = "https://www.epa.gov/sites/default/files/2021-04/nla_2017_water_chemistry_chla-data.csv",
  sites = "https://www.epa.gov/sites/default/files/2021-04/nla_2017_site_information-data.csv",
  secchi = "https://www.epa.gov/sites/default/files/2021-04/nla_2017_secchi-data.csv",
  landscape = "https://www.epa.gov/system/files/other-files/2022-07/nla2017_landMets.csv"
)
nla_dir <- if (length(args) == 3L) args[3L] else tempdir()
read_nla <- function(name) {
  path <- file.path(nla_dir, basename(nla_files[[name]]))
  if (!file.exists(path)) utils::download.file(nla_files[[name]], path, mode = "wb")
  table <- utils::read.csv(path, check.names = FALSE)
  table <- table[which(table$VISIT_NO == 1L), , drop = FALSE]
  table
}
first_visit <- function(table) {
  stopifnot(!anyDuplicated(table$SITE_ID), all(ids %in% table$SITE_ID))
  table[match(ids, table$SITE_ID), , drop = FALSE]
}

# Water chemistry is long; reshape the regular samples to one column per
# analyte. Censored entries such as "< 0.03" and blanks become NA.
chemistry <- read_nla("chemistry")
stopifnot(all(chemistry$SAM_CODE == "REGULAR"),
          !anyDuplicated(chemistry[c("SITE_ID", "ANALYTE")]))
analyte <- function(code) {
  rows <- chemistry[chemistry$ANALYTE == code, , drop = FALSE]
  value <- suppressWarnings(as.numeric(rows$RESULT[match(ids, rows$SITE_ID)]))
  unname(value)
}
# The public table must reproduce the packaged nutrients exactly (TN in mg/L).
stopifnot(isTRUE(all.equal(analyte("PTL"), environment$TP)),
          isTRUE(all.equal(analyte("NTL") * 1000, environment$TN)),
          isTRUE(all.equal(analyte("CHLA"), environment$Chla)))

sites <- first_visit(read_nla("sites"))
stopifnot(isTRUE(all.equal(sites$LON_DD83, coordinates$longitude)),
          isTRUE(all.equal(sites$LAT_DD83, coordinates$latitude)))
secchi <- first_visit(read_nla("secchi"))
land <- first_visit(read_nla("landscape"))
land_sum <- function(columns) unname(rowSums(land[columns]))

predictors <- data.frame(
  pH = analyte("PH"),
  conductivity = analyte("COND"),
  ANC = analyte("ANC"),
  DOC = analyte("DOC"),
  colour = analyte("COLOR"),
  turbidity = analyte("TURB"),
  lake_area = sites$AREA_HA,
  lake_depth = secchi$INDEX_SITE_DEPTH,
  elevation = sites$ELEVATION,
  watershed_area = land$WSAREASQKM,
  agriculture = land_sum(c("PCTCROP2011", "PCTHAY2011")),
  urban = land_sum(c("PCTURBOP2011", "PCTURBLO2011", "PCTURBMD2011", "PCTURBHI2011")),
  forest = land_sum(c("PCTDECID2011", "PCTCONIF2011", "PCTMXFST2011")),
  wetland = land_sum(c("PCTWDWET2011", "PCTHBWET2011")),
  air_temperature = land$TMEAN8110,
  precipitation = land$PRECIP8110,
  ecoregion = factor(sites$AG_ECO9, levels = c("CPL", "NAP", "NPL", "SAP", "SPL",
                                               "TPL", "UMW", "WMT", "XER")),
  row.names = ids
)
stopifnot(!anyNA(predictors$ecoregion), all(predictors$lake_area > 0),
          all(predictors[c("agriculture", "urban", "forest", "wetland")] >= 0 &
                predictors[c("agriculture", "urban", "forest", "wetland")] <= 100.001,
              na.rm = TRUE))

# The nutrients stay first; the public predictors follow in the same table.
# The ecoregion factor is kept apart, like amazon_fish$basin, so the
# environment table remains numeric.
ecoregion <- setNames(predictors$ecoregion, ids)
environment <- cbind(environment, predictors[setdiff(names(predictors), "ecoregion")])
epa_lakes <- list(community = community, environment = environment,
                 coordinates = coordinates, ecoregion = ecoregion)
save(epa_lakes, file = "data/epa_lakes.rda", compress = "xz", version = 2L)
