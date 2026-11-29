# Rules fixed before any Phase IX model was fitted

Written 2026-11-29 after the data audit (`results/audit_*.csv`) and before the model runs.

**Disclosure.** A preliminary run of the Phase VII pairwise model on this data set (`phase7_dynamic_components/results/finland_*.csv`) was seen before this file was written. It used the same predictors, apart from crop cover (see below). Phase IX is therefore not a blind confirmation. The rules below fix the choices that could otherwise follow results.

## Data
1. Unit: one survey of one route in one year (4,767 events, 566 routes). Counts are inner plus outer belt counts. The two repeated route-years keep their first row.
2. Eligible: every survey with all predictors. No route is excluded for having few years. Missing surveys are never absences. *Amended 2026-11-29: the first version dropped 41 surveys on four island routes (no ERA5-Land value) and, in the radius sensitivity, 78 more (incomplete 2025-2026 MODIS maps). Both gaps are now filled (wide climate fill for the four islands; last valid land-cover year carried forward), so all 4,767 surveys on 566 routes are eligible. The earlier results used the reduced set and are being refitted.*
3. Species: all recorded taxa, including rare ones.
4. Predictors: breeding-season temperature (May-July ERA5-Land mean), log breeding-season rainfall, MODIS forest and wetland cover, log GHSL built surface. **Crop cover is excluded**, because 97% of eligible surveys have zero crop cover in a 3 km buffer. This rule uses the distribution only. It is stated before any fit and applies to any predictor with more than 95% identical values.
5. Geography: route centroid latitude and longitude; mean pairwise great-circle distance in the joint model.
6. Land cover is annual only up to 2024 (the 2025-2026 values use the 2024 map), and its within-route variation is small (audit_variance.csv). Built surface is interpolated between five-year epochs. Neither is a measured annual human footprint.

## Analyses
7. Orders q = 2, 3, 4, 6. Metrics: incidence and relative abundance. No order, metric or lag is dropped because of its result.
8. Local and matched dynamics: the annual transition (lag 1 year) is primary. Lags of 5 and 10 years are complementary.
9. Validation: held-out dates in three blocks, random held-out route blocks, and latitude bands as an extrapolation sensitivity. Primary interpretation uses temporal blocks for dynamics and joint fits; held-route blocks are reported alongside.
10. Sampling budget: matched-dynamics budgets of 64, 128, 256 and 512 combinations per date contrast, and joint budgets of 224, 448, 896 and 1792, are compared at q = 2 and q = 6 for incidence with three sampling seeds. The final budget is the smallest one for which the next larger budget changes the full-model skill by less than 0.01 and keeps predictor ranks with Spearman correlation at least 0.9. If none qualifies, the largest budget is used and this is stated.
11. Importance: Phase VIII held-out Shapley values. Attribution schemes are run separately: individual predictors, position versus spread, initial versus change blocks, and climate versus land cover versus built surface (grouped, because temperature and built surface correlate at 0.49).
12. A predictor ranking counts as strong only if the full model beats the nuisance-only model on held-out data (positive skill). Otherwise rankings are reported as not supported.
13. Primary conclusions use the geography-adjusted fits. Unadjusted fits are reported for comparison.

## Expected, so that failures are visible
14. Spatial turnover is expected to be well predicted, with temperature leading.
15. Gain and loss dynamics are expected to have small skill, as in the Phase VII and Phase VIII lake results.
16. Land cover is expected to carry little temporal signal, since it changes little within a route.

*Amendment, before any convergence run:* the first draft listed joint budgets of 112, 224 and 448. A timing check (3-4 seconds per joint fit at 224) showed the larger set is affordable, so it replaces the first. No result had been produced at that point.
