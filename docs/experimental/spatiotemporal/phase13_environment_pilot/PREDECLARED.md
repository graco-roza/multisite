# Phase XIII pilot: annual climate and the joint model on multi-year resurveys

A first, small version. Written before any climate was downloaded or any model was fitted. Model: Phase VI-VIII, unchanged.

## Scope
- Regions: resurvey regions from the Blowes compilation (Phase XII rebuild) with real site coordinates (all sites georeferenced and more than one distinct coordinate) and at least 10 sampled years (years with at least 4 sites). 44 regions from 24 datasets were counted in Phase XII.
- Sites: those present in at least 70% of the region's sampled years. Incidence only.
- Predictors: annual mean air temperature and annual total precipitation at the region centroid (ERA5-based Open-Meteo archive) for terrestrial and freshwater regions; annual mean sea-surface temperature (HadISST, 1 degree) for marine regions. Same value for every site of a region in a year, so the spatial class has no spread and the temporal and mixed classes carry position and spread across years. Land use and human-pressure layers are not used in this pilot.
- Model: the Phase VIII joint driver (`st8_joint`): spatial, temporal and mixed combinations, fractional-logistic ridge, geography and lag as nuisance, orders 2 and 4, held-out year blocks (three blocks). Grouped predictive Shapley importance for the two predictors, with and without geography.
- Synthesis: one result per region; datasets (studies) resampled as clusters; regions are never pooled as combinations.

## Expectations (directions fixed in advance, none certain)
1. Held-out skill over the nuisance-only model is positive for the temporal and mixed classes in a minority of regions and near zero for the spatial class (no spatial spread).
2. Temperature is not systematically more important than precipitation; there is no expected sign.
3. Skill and importance vary strongly among regions; no pooled effect is claimed unless the study-level interval excludes zero.

## Rules for what counts as a result
A predictor is called informative in a region only if its held-out importance is positive and the full model beats the nuisance-only model on held-out loss. Negative values are kept. Pilot results are suggestive, not a global test.

## Addendum: land cover (written before the land-cover data were fetched)
- Source: MODIS MCD12Q1 (IGBP, LC_Type1, 500 m, annual) through the ORNL DAAC subset service (no account), a 5 km x 5 km window (about 11 x 11 pixels) centred on the region centroid, one value per year.
- Predictors: share of woody cover (IGBP classes 1-5 and 8-9) and share of human-modified cover (croplands 12, urban 13, cropland mosaic 14). Marine regions are excluded; the series start in 2001, so earlier years are dropped and a region needs at least 8 years from 2001.
- Comparison: the same model and the same restricted site-years with climate only, and with climate plus land cover; land cover is judged by the change in held-out skill and by its grouped importance (four groups: temperature, precipitation, woody, human-modified).
- Regions whose sites span more than 5 km are flagged because the centroid window does not describe them; a sensitivity run keeps only regions of at most 5 km extent.
- Expectation: land cover changes slowly and MODIS is noisy, so the gain over climate alone is small. No direction is claimed for individual regions.
