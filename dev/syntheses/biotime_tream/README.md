# BioTIME + TREAM synthesis: data preparation and predictor harmonisation

**Question for the later analysis**: do opposing environmental drivers compensate for one another, masking regional homogenisation or differentiation across occupancy gradients and numerical dominance? **This directory holds data preparation only.** No models, null models or biodiversity analyses are run here, and the existing analyses (`dev/benchmarks`, `dev/case_studies/tream_haase2023`) are untouched.

## Scripts
* `00_common.R`: paths and the rules shared by both datasets (5 km radius, 12-month climate window, dataset coverage windows, ESA CCI classes).
* `01_tream_prepare.R`: TREAM sites, site-years and communities; exclusions; site identity checks; duplicates between programmes. Run with `Rscript dev/syntheses/biotime_tream/01_tream_prepare.R`. Outputs to `prepared/` (git-ignored, regenerable) and `results/`.
* `02_tream_summary.R`: coverage, sampling consistency, projected predictor availability, eligible metacommunities (`results/`).
* `results/predictor_specification.csv`: the four predictors and the identical extraction rules for both datasets.
* **Not yet written / not yet run**: `02_biotime_prepare.R` (needs BioTIME on disk) and `03_extract_predictors.R` (needs the TerraClimate and ESA CCI sources below). See `PREPARATION_SUMMARY.md`.

## Rules (identical for both datasets)
* Original sampling coordinates are kept as given; no grid thinning or spatial aggregation. Site identity is the dataset's persistent site identifier with fixed coordinates; a site with changing coordinates would be reported and set aside.
* Within-site replicates (several sampling events in a site-year) are pooled: abundances summed, presence as the union; the number of events and the median sampling month are stored. TREAM has exactly one sampling event per site-year.
* Excluded: marine communities, upstream-catchment predictors (TREAM's own upstream crop and urban cover), and dam impact. TREAM's own tmax and ppt values are not used (they come from a different extraction); they can be used later only to check ours.
* Overlapping programmes: sites of different programmes within 100 m with overlapping years are the same place monitored twice; the site with the longer record is kept. Programmes within 1 to 5 km are listed in `results/tream_overlap_candidate_pairs_within_5km.csv` and not removed.
* Taxa: finest consistent resolution within each programme (`dev/case_studies/tream_haase2023/00_taxonomy.R`: a lineage with a coarser record anywhere in the programme is kept coarse everywhere).
* Predictors: see `results/predictor_specification.csv` (TerraClimate tmax mean and ppt sum over the 12 months before the reference month; ESA CCI cropland and urban percentage inside 5 km of the site in the sampling year).
