# Phase 10 pilot: SYKE lake phytoplankton (decided before any model was fitted)

Question: does the same plain run (one in-sample fit plus a basic hold-out) work on a second, very different monitoring data set?

- **Data:** SYKE Kplank phytoplankton samples (`phyto_wide.csv`, 24,722 samples, 3,704 lakes, 1,802 taxa). Missing values are absences.
- **Survey unit:** lake-year. Samples taken in June to September are pooled; a taxon is present if present in any of them. Years 1990 to 2025 (before 1990 sampling is rare). No lake is dropped for having few visits.
- **Predictors (fixed):** summer (June to September, surface 0 to 5 m) means from the SYKE VESLA water-quality table, joined by station ID: log total phosphorus, log total nitrogen, log colour, pH. Water temperature (33% coverage) and chlorophyll (part of the response) are not used. Geographic distance is in the model as usual and carries the climate gradient.
- **Surveys without chemistry** cannot be used without imputation; their number is reported.
- **No tuning:** same model options as the bird run (q = 2 and 4, incidence, 2,000 pairs per class, ridge .01). Nothing is chosen for its result.
- **Checks:** one in-sample fit, then 5-fold hold-out of lakes and a hold-out of the last 3 years.
