# Phase XV — BioTIME at grid-cell level with annual climate and land cover

Branch `experimental/spatiotemporal-gdum`. Model, Phase VI–VIII code and the Phase XIII driver unchanged. Protocol in [PREDECLARED.md](PREDECLARED.md) (committed before any model was fitted; one amendment, also before fitting: a single joint model with all predictors instead of separate climate and climate-plus-land runs).

## What was run
- **Data:** BioTIME v2 (2025 release, local copy; not committed). Species-resolution records from 2001. Unit = 0.5° cell; communities are cell-year presence/absence after sample-based rarefaction (k = 1 to 10 samples per cell-year, set per study; seed 15, second draw seed 16).
- **Studies kept:** 10 of 12 screened (≥8 cells with ≥15 years). 428 and 785 fell below 8 cells after rarefaction. The 10: Swedish Bird Survey (201 cells), French river fish database (4 studies: 17–216 cells), UK freshwater fish surveys NFPD (2 studies: 34–38 cells), North American amphibian monitoring (37 cells), Finnish electrofishing register (8), New York fish survey (9). Six source databases (the bootstrap clusters). `results/regions.csv`.
- **Environment:** ERA5-Land monthly (annual mean temperature, annual precipitation) and MODIS MCD12Q1 woody and human-dominated fractions (2 km buffer, 500 m), all extracted in Google Earth Engine at the 723 cell centroids for 2001–2023 (`scripts/gee_export.js`, `06_import_gee.R`). This replaces the Open-Meteo and ORNL downloads, which hit a daily request limit.
- **Model:** `st8_joint`, q = 2 and 4, held-out year blocks, balanced weighting, geography in the nuisance set, pair budget 300 (sensitivity: 1500).

## Result (predeclared summary; region = study, cluster bootstrap by database, 2000 draws)

Held-out skill of the environment over the geography-and-lag model:

| q | class | mean skill | 95% interval | share of studies > 0 |
|---|---|---|---|---|
| 2 | spatial | 0.099 | 0.035 to 0.201 | 0.9 |
| 2 | mixed | 0.080 | 0.023 to 0.191 | 0.8 |
| 2 | temporal | -0.007 | -0.047 to 0.011 | 0.5 |
| 4 | spatial | 0.063 | -0.033 to 0.225 | 0.7 |
| 4 | mixed | 0.059 | -0.013 to 0.200 | 0.7 |
| 4 | temporal | -0.010 | -0.076 to 0.031 | 0.5 |

**Decision rule (predeclared):** claim a general effect only if the interval excludes zero in the temporal and mixed classes at both orders. **Not met.** There is no environmental skill for year-to-year change in composition at either order.

What the data do support: environment explains some **spatial** turnover at q = 2 (and the mixed class, which contains spatial differences), beyond geography. Predictor importance at q = 2, spatial class: temperature 0.055, human-dominated cover 0.020 (interval 0.009 to 0.037), woody cover 0.013 (0.002 to 0.030), precipitation 0.013 (interval includes zero).

## Robustness
- Second rarefaction draw (seed 16) and pair budget 1500 give the same pattern: spatial and mixed positive at q = 2, temporal about zero (`summary_skill_climate_land_s16.csv`, `_b1500.csv`). At q = 4 the spatial and mixed intervals include zero in two of three runs.
- Without the Swedish Bird Survey (the largest gain, 0.375 spatial): q = 2 spatial 0.068 (0.017 to 0.124), mixed 0.052 (0.011 to 0.121); temporal 0.005 (-0.006 to 0.014). Fish only (8 studies, 4 databases): spatial 0.052 (0.003 to 0.091), mixed 0.034 (-0.005 to 0.070); q = 4 about zero (`sensitivity_leave_out.csv`).
- Gains are concentrated in the birds (0.38 spatial) and amphibians (0.19); fish studies are mostly small (-0.06 to 0.15).

## Interpretation and limits
- The temporal result is the informative one for the homogenisation question: annual climate and land cover do not predict year-to-year compositional change in these cells. This agrees with Phase XIII (27 regions, climate and land cover, no temporal skill).
- The spatial gain reflects environmental gradients between cells (land cover varies far more between cells than within a cell across years; median within-cell SD about 0.01), not environmental change.
- Only 10 studies and 6 databases, one third of them tiny (8–17 cells). Intervals are wide and the bird study carries much of the effect.
- Cells are 0.5°, communities are rarefied to 1–10 samples (usually 1), so cell-years are sparse; presence/absence only. Land cover is coarse (500 m, 2 km buffer); ERA5-Land is 0.1°.
- Pair budget 300 is a small sample of site pairs; the 1500 check agrees.
- Study selection used duration and cell coverage only, not outcomes; all fitted studies are reported.

## Files
`results/`: `regions.csv`, `climate_cell_year.csv`, `landcover_cell_year.csv` (public ERA5-Land and MODIS values at cell centroids), `joint_*_climate_land*.csv`, `summary_skill_*`, `summary_importance_*`, `regions_informative_*`, `skill_by_study_*`, `summary_by_realm_*`, `sensitivity_leave_out.csv`. `figures/skill_climate_land.png|pdf`. `scripts/` 01–07 and `gee_export.js` (cell ids are row numbers of `cells.csv`, rebuilt by `01`).
