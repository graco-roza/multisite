# Phase XVI — BioTIME as it comes (127 studies), joint model with annual climate and land cover

Branch `experimental/spatiotemporal-gdum`. Model and Phase VI–VIII code unchanged. Protocol: [PREDECLARED.md](PREDECLARED.md) (committed before fitting). This phase supersedes the Phase XV selection; it takes every BioTIME study with a usable structure and leaves explanation of between-study differences to a later meta-analysis. Nothing below is a pooled confirmatory claim.

## What was run
- **Data:** BioTIME v2 (2025 release, local copy, not committed). Species-resolution records from 2001 with coordinates: 558 studies. Sites are 0.25° cells, communities are cell-year presence/absence over all samples, **no rarefaction**, at most 300 cells per study (the cells with most years).
- **Eligibility (structure only):** at least 3 years, 4 cells, 30 cell-years and 10 species. **127 studies**, 12,839 cells, 72,376 cell-years (14 taxon-by-realm groups; 62 marine, 32 freshwater, 33 terrestrial).
- **Environment:** annual mean temperature and annual precipitation (ERA5-Land), woody and human-dominated land-cover fractions (MODIS MCD12C1 class percentages, 0.05° averaged to 0.25°), 2001–2023, exported once as global rasters from Google Earth Engine and extracted at cell centres. Checked against independent point extractions of the same cells (Phase XV): correlation 0.996 (temperature) and 0.991 (precipitation). **Marine cells:** ERA5-Land has no sea values, so temperature is annual HadISST sea-surface temperature (1°; 40% of cell-years); precipitation is absent and land cover is zero, so marine studies are effectively temperature-only.
- **Model:** `st8_joint`, q = 2 and 4, held-out year blocks, balanced weighting, geography in the nuisance set, pair budget 300 (sensitivity 1500). A variable is used in a study only if it varies (SD > 0.01) and is not mostly missing.

## Outcome of fitting
| | studies |
|---|---|
| eligible | 127 |
| fitted at q = 2 | 116 (spatial, mixed); 115 also with a temporal class |
| fitted at q = 4 | 114 (spatial, mixed); only **62** with a temporal class |
| not estimable | 7 studies with exactly 3 years (held-out year blocks need more) |
| model error | 4 freshwater fish studies (S824–S827, 9–11 years): a held-out fold had too few pairs inside the frozen code; not altered |

The 1500-pair run reproduces the same statuses. Failures: `results/failures_b300.csv`.

## Held-out skill of the environment (one value per study; descriptive)
| q | class | studies | mean | median | share > 0 |
|---|---|---|---|---|---|
| 2 | spatial | 116 | 0.055 | 0.038 | 0.72 |
| 2 | mixed | 116 | 0.053 | 0.036 | 0.73 |
| 2 | temporal | 115 | -0.001 | 0.008 | 0.56 |
| 4 | spatial | 114 | 0.002 | 0.029 | 0.70 |
| 4 | mixed | 114 | 0.019 | 0.034 | 0.74 |
| 4 | temporal | 62 | -0.015 | 0.020 | 0.61 |

- **Spatial and mixed classes:** the environment adds held-out skill in about 72–74% of studies at q = 2. The distribution is wide (from about -0.35 to +0.46) and right-skewed: a minority of studies gain a lot (fish, invertebrates and birds with skill up to 0.3–0.46), most gain a little.
- **Temporal class:** centred on zero (mean -0.001, median 0.008 at q = 2). Annual variation in climate and land cover does not, on average, predict year-to-year change in composition. Temperature is the most useful predictor for spatial and mixed (mean importance 0.039 and 0.036), woody and human cover next (0.018–0.021), and precipitation contributes nothing (-0.015 to -0.025). For the temporal class temperature is about 0 (-0.0006).
- **By realm (q = 2, median skill; share of studies > 0):** terrestrial spatial 0.084 (0.81, 27 studies), freshwater spatial 0.059 (0.81, 32), marine spatial 0.010 (0.63, 57). Temporal medians are 0.001 to 0.010 in all three. Marine studies have the weakest spatial and mixed gain, but they carry only temperature (see limits).
- **By taxon (q = 2, median spatial skill):** birds 0.049 (14), fish 0.044 (38), invertebrates 0.043 (40), plants 0.031 (10); mammals and 'multiple' (4 and 9) near zero.
- **Descriptors:** rank correlations of skill with years, cells, cell-years, share of repeated cells, extent, species, effort and richness are all weak (|rho| ≤ 0.16; `descriptor_correlations_q2_b300.csv`). Share of repeated cells: +0.07 to +0.10 with spatial and mixed skill, -0.11 with temporal. Studies with more years have slightly lower temporal skill (-0.16). Nothing here is tested; these are inputs for the meta-analysis.

## Robustness
Pair budget 1500 versus 300: rank correlation of study skills 0.90 (spatial), 0.88 (mixed), 0.85 (temporal); medians 0.043/0.037/0.007 versus 0.038/0.036/0.008.

## Not done in this phase (stated in the protocol, not run)
A second seed for the 300-cell cap (only studies with more than 300 cells are affected) and the rarefied copy for studies where richness tracks effort. Effort and richness correlate weakly with skill (rho -0.14 to +0.01), but this is not a substitute for the rarefied check.

## Limits
- The 127 studies are not independent: many share a source database (for example the French river fish database, the UK freshwater fish surveys, the Swedish Bird Survey); the meta-analysis should use the database as a grouping term.
- Studies with 3 years cannot be evaluated (7 studies); the temporal class at q = 4 exists for only 62 studies, so q = 4 temporal results are a selected subset (repeating cells and enough years).
- Marine studies (62 of 127) use sea-surface temperature at 1° and no precipitation or land cover. Their lower skill may reflect missing predictors and not biology.
- No rarefaction: effort differences can enter the spatial signal (see above). Cells are 0.25°; land cover is coarse; communities are presence/absence.
- Pair budget 300 samples few pairs per study; the 1500 check agrees.
- Skill is the held-out gain over geography and lag, not a measure of homogenisation or differentiation.

## Files
`results/`: `study_structure.csv` (descriptors for all 558 studies and eligibility), `meta_input_b300.csv` and `_b1500.csv` (skill by class, order, study, plus descriptors), `joint_*_b300|b1500.csv`, `failures_*.csv`, `importance_overview_*.csv`, `descriptives_by_realm|taxon_q2_*.csv`, `descriptor_correlations_q2_*.csv`. The cell-year environment table (22 MB, derived from the public ERA5-Land and MODIS rasters) is not committed; `scripts/gee_rasters.js` and `02_extract_env.R` regenerate it. `figures/skill_by_taxon_q2.png`, `skill_vs_repeat_q2.png`.

## Erratum (added in Phase XVII)
The realm split of the 127 eligible studies is **62 marine, 36 freshwater and 29 terrestrial** (the text above says "62 marine, 32 freshwater, 33 terrestrial", a miscount). The land-cover rasters are MODIS **MCD12C1** averaged to 0.25 degrees (the repository file `scripts/gee_rasters.js` is the first MCD12Q1 draft that failed and was not used); the scripts as executed are archived in `phase17_compensation/scripts/gee_rasters_as_executed.js`.
