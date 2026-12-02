# BioTIME + TREAM synthesis: data preparation and predictor harmonisation

**Question for the later analysis**: do opposing environmental drivers compensate for one another, masking regional homogenisation or differentiation across occupancy gradients and numerical dominance? **This directory holds data preparation only.** No models, null models or biodiversity analyses are run here, and the existing analyses (`dev/benchmarks`, `dev/case_studies/tream_haase2023`) are untouched.

## Scripts (run all with `bash dev/syntheses/biotime_tream/run_preparation.sh`)
* `00_common.R`: paths and the rules shared by both datasets.
* `01_tream_prepare.R`, `02_tream_summary.R`: TREAM sites, site-years and communities, exclusions, overlap checks, coverage.
* `02_biotime_prepare.R`: the same for BioTIME v2, plus overlaps with TREAM and within BioTIME, and the extraction scope.
* `03_extract_terraclimate.R <tag>`: TerraClimate temperature and precipitation (remote OPeNDAP block reads, checkpointed).
* `04_extract_landcover.R <tag>`: ESA CCI cropland and urban percentage within 5 km (remote COG windows, checkpointed).
* `05_summary.R`: coverage, sampling consistency, predictor availability and missing values, eligible metacommunities, and a check against TREAM's published climate values.
* `PREPARATION_SUMMARY.md`: the numbers. `results/`: all summary tables. `prepared/` (git-ignored): site-years, communities, predictors.

## Rules (identical for both datasets)
* Original sampling coordinates are kept as given; no grid thinning or spatial aggregation. Site identity is the dataset's persistent site identifier with fixed coordinates; a site with changing coordinates would be reported and set aside.
* Within-site replicates (several sampling events in a site-year) are pooled: abundances summed, presence as the union; the number of events and the median sampling month are stored. TREAM has exactly one sampling event per site-year.
* Excluded: marine communities, upstream-catchment predictors (TREAM's own upstream crop and urban cover), and dam impact. TREAM's own tmax and ppt values are not used (they come from a different extraction); they can be used later only to check ours.
* Overlapping programmes: sites of different programmes within 100 m with overlapping years are the same place monitored twice; the site with the longer record is kept. Programmes within 1 to 5 km are listed in `results/tream_overlap_candidate_pairs_within_5km.csv` and not removed.
* Taxa: finest consistent resolution within each programme (`dev/case_studies/tream_haase2023/00_taxonomy.R`: a lineage with a coarser record anywhere in the programme is kept coarse everywhere).
* Predictors: see `results/predictor_specification.csv` (TerraClimate tmax mean and ppt sum over the 12 months before the reference month; ESA CCI cropland and urban percentage inside 5 km of the site in the sampling year).
