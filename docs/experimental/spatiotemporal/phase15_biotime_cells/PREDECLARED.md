# Phase XV — BioTIME at grid-cell level with annual climate and land cover: predeclared protocol

Written before any model was fitted. Model architecture, Phase VI–VIII code and the Phase XIII driver are used unchanged.

## Data
BioTIME v2 (2025 release; local copy supplied by the user, not committed). Records from 2001 onwards with coordinates.

## Units
- Region = BioTIME study. Dataset (for the cluster bootstrap) = the study TITLE in the metadata (several studies share one source database).
- Site = 0.5 x 0.5 degree cell. All samples in a cell and year are one community. Sites need not be the same routes or points across years.
- A cell is kept if it has at least 15 years with communities after rarefaction. A study is kept if it has at least 8 such cells and at least 10 species.

## Sampling effort
Sample-based rarefaction: a sample = distinct SAMPLE_DESC (+ date). Per study, k = the 25th percentile of samples per cell-year among cells with at least 15 years, bounded to 1..10. Cell-years with fewer than k samples are dropped; the others contribute k randomly drawn samples (seed 15). Presence/absence is taken over the drawn samples. A second draw (seed 16) is run as a sensitivity check on the headline summary.
Only species-resolution records are used.

## Candidate studies (screened by duration and cell coverage, not by outcome)
Those with at least 8 cells sampled in at least 15 years since 2001: 831, 634, 918, 833, 846, 848, 693, 784, 832, 785, 821, 428.

## Environment
- Temperature and precipitation: annual mean and annual sum per cell-year at the cell centroid of the records (Open-Meteo ERA5 archive; marine cells: HadISST sea-surface temperature).
- Land cover: MODIS MCD12Q1 woody and human-dominated fractions within 2 km of the cell centroid (terrestrial and freshwater only); used only if it varies across years (SD > 0.01) in that cell. Climate and land cover enter ONE joint model together (temperature, precipitation, woody, human); there are no separate climate-only and climate-plus-land runs.

## Model
Amendment (before any fitting): single joint model with all predictors above; land-cover variables with SD <= 0.01 across the region's site-years are dropped. `st8_joint`, orders q = 2 and 4, held-out year blocks, budget 300, balanced weighting, geography in the nuisance set (as Phase XIII). A predictor is informative in a region only if held-out importance > 0 and held-out skill > 0.

## Summary and decision rules
- Region is the unit. Study-level cluster bootstrap by dataset (2000 draws).
- Report mean held-out skill by class (spatial, temporal, mixed) and order, share of regions with positive skill, and importance of each predictor.
- Claim a general climate or land-cover effect only if the bootstrap interval for mean skill excludes zero in the temporal and mixed classes at both orders. Otherwise report no general effect.
- Report by realm and by number of cells and years (descriptive meta-regression only; no confirmatory tests).
- Report every region that fails, and why.

## Not done
No model changes, no new predictors, no tuning on outcomes. Raw BioTIME and climate responses stay outside the repository.
