# Preparation summary: BioTIME + TREAM (data preparation and predictor harmonisation only)

No models, null models or biodiversity analyses were run. Rerun everything with `bash dev/syntheses/biotime_tream/run_preparation.sh` from the repository root (extractions are checkpointed and resume after an interruption). Large prepared tables are in the git-ignored `prepared/`; the tables cited here are in `results/`.

## Sources
* **TREAM**: `benchmark_data/dataset7_tream_bagit` (Welti et al. 2024). Its own climate and upstream land-cover values are not used.
* **BioTIME v2 (2025)**: `biotime_v2_rawdata_2025.rds` and `biotime_v2_metadata_2025.csv` from the HIATES temporal-validation folder (`HIATE/S8_Sensitivity_analysis/environmental_predictors`). The HIATES extraction script there was checked but not reused: it uses a 2 km buffer, an annual calendar-year mean temperature and a combined human land-cover class, which differ from this specification.
* **TerraClimate**: read remotely from the NKN THREDDS aggregation (OPeNDAP, 1950 to 2025), one request per 1 degree block of sites; no files downloaded.
* **ESA CCI land cover**: read remotely from the open cloud-optimized GeoTIFFs on Microsoft Planetary Computer (anonymous, 1992 to 2020); only small windows around the sites are read. The 2021 and 2022 maps need a Copernicus login and were not used.

## Identical rules for both datasets (`results/predictor_specification.csv`, `00_common.R`)
* Original coordinates; no gridding, thinning or aggregation. Within-site replicates pooled per site-year (abundance summed; presence as the union); events and the median sampling month are recorded.
* Temperature: mean of monthly TerraClimate tmax over the 12 months before the reference month (median sampling month; when unknown, the 12 months ending in December of the sampling year). Precipitation: sum over the same months. The grid cell containing the site; the nearest non-empty cell when that cell is empty (12 BioTIME sites).
* Agriculture and urban cover: percentage of valid ESA CCI pixels within 5 km of the site in the sampling year (cropland classes 10, 11, 12, 20, 30; urban class 190).
* Excluded: marine studies, upstream-catchment predictors and dam impact. Finest consistent taxonomic resolution within each programme or study.
* Duplicates: the same place (within 100 m), overlapping years and the same taxonomic group. TREAM is kept over BioTIME, and the longer record is kept within a dataset. Co-located surveys of a different taxonomic group are kept (266 BioTIME sites, mostly UK Environment Agency and French ASPE fish surveys at TREAM invertebrate sites).

## TREAM
* **Retained**: 47 programmes, 1,810 sites, 26,578 site-years (1968 to 2020). Removed: 2 empty rows, 2 duplicated locations named in the data descriptor, 4 sites that duplicate a site of another programme. Spain_3_1 and Spain_3_2 have 29 interleaved sites within 1 km of each other; they are kept as two programmes and this needs a decision.
* **Sampling consistency**: one sampling event per site-year; median 11 years per site; most sites have gaps between sampling years; the sampling month varies within a site by about 2 months; 24 site-years (Italy_1) have no usable month.
* **Predictors**: temperature and precipitation for all 26,578 site-years; land cover for all 25,245 site-years in 1992 to 2020 (1,333 earlier site-years, mostly Germany_2_1, have no map). No missing values inside the map years.
* **Check of the TerraClimate extraction** against the 12-month values published with TREAM (same source, independent extraction): r = 0.98 for temperature (ours 0.74 °C lower on average) and r = 0.93 for precipitation (ours 9% higher, median ratio). The offsets are consistent with a different alignment of the 12-month window; the specification here is the 12 months before the sampling month.
* **Eligible metacommunities**: 41 of 47 (1,797 sites, 25,198 complete site-years). Not eligible: six programmes with a single site or without land-cover years.

## BioTIME
* **Retained**: 439 studies, 42,858 sites, 259,257 site-years (1898 to 2023). Steps: 708 studies, of which 229 marine removed; 30,793 sites sampled in only one year removed (no persistent identity); 297,396 records identified only above genus level dropped, because BioTIME has no lineage table to merge them (the median study loses none; 64 of 477 studies lose more than 10% of records); 1,119,137 species records merged into their genus where the study also records the genus; 14 invertebrate sites duplicating TREAM sites and 1,840 sites duplicating another BioTIME study removed.
* **Sampling consistency** (all retained studies): median 2 sites and 23 site-years per study; median 5 years per site; about half of the sites have gaps; 51% of site-years pool more than one sampling event; 42% of site-years have no sampling month. Within the extraction scope the figures are 37% and 7%.
* **Extraction scope**: site-years in 1992 to 2020 of studies with at least one pair of sites sampled in two common years (212 studies, 41,882 sites, 232,695 site-years). The rest cannot give order-2 transitions with all four predictors and were not extracted.
* **Predictors** in the scope: land cover for all 232,695 site-years; temperature and precipitation missing for 23 site-years at 4 sites outside TerraClimate's latitude range; 12 sites use the nearest non-empty cell. Value ranges are in `results/predictor_value_ranges.csv`.
* **Eligible metacommunities**: 211 studies (41,878 sites, 232,672 complete site-years): 87 freshwater (46 fish, 28 invertebrates, 6 plants and others) and 124 terrestrial (42 plants, 33 invertebrates, 22 birds, 14 mammals, 6 amphibians and others).

## Both datasets
252 eligible metacommunities (41 TREAM, 211 BioTIME), 43,675 sites and 257,870 site-years with all four predictors. Per programme or study: `coverage_and_sampling_consistency_by_programme.csv`, `predictor_availability_by_programme.csv`, `eligible_metacommunities.csv`; totals in `synthesis_totals.csv`, `predictor_missing_values_by_dataset.csv` and `eligible_metacommunities_by_realm_and_taxon.csv`.

## Open points
* Spain_3_1 and Spain_3_2: merge or keep separate.
* BioTIME coarser-than-genus records are dropped rather than merged; a taxonomic backbone (for example GBIF) would allow the TREAM-style lineage collapse.
* Land cover stops in 2020 (open maps); 2021 to 2022 would need the Copernicus maps or Earth Engine.
* Many BioTIME studies have two to a few sites; eligibility applies no minimum, as requested.
