# Shared settings for the BioTIME + TREAM synthesis (data preparation only; no models or biodiversity analyses).
suppressMessages(library(data.table))
ROOT <- "/Users/graco-roza/Library/CloudStorage/OneDrive-UniversityofHelsinki/Admin/Academic-History/Post-graduation-UERJ/Doutorado/Capitulo IV/benchmark_data"
TREAM_DIR <- file.path(ROOT, "dataset7_tream_bagit", "data")
BIOTIME_DIR <- "/Users/graco-roza/Library/CloudStorage/OneDrive-UniversityofHelsinki/Research/Active-Manuscripts/HIATES/HIATE/S8_Sensitivity_analysis/environmental_predictors"   # BioTIME v2 (2025): biotime_v2_rawdata_2025.rds and biotime_v2_metadata_2025.csv
SYN <- "dev/syntheses/biotime_tream"; PREP <- file.path(SYN, "prepared"); RES <- file.path(SYN, "results")
dir.create(PREP, showWarnings = FALSE, recursive = TRUE); dir.create(RES, showWarnings = FALSE, recursive = TRUE)
# Rules shared by both datasets
RULES <- list(
  duplicate_site_km = 0.1,            # sites of different programmes closer than this are the same place monitored twice
  radius_km = 5,                      # land cover is the percentage of the pixels inside a circle of this radius around the original site coordinates
  climate_months = 12,                # temperature and precipitation use the 12 months before the reference month
  terraclimate_first = c(1950, 1), terraclimate_last = c(2025, 12),     # TerraClimate monthly coverage (NKN THREDDS aggregation)
  esacci_first = 1992, esacci_last = 2020,                              # ESA CCI land cover annual maps available as open cloud-optimized GeoTIFFs (Microsoft Planetary Computer)
  esacci_agriculture = c(10, 11, 12, 20, 30), esacci_urban = 190)      # CCI classes: cropland (rainfed, irrigated, mosaic cropland > 50%) and urban areas
