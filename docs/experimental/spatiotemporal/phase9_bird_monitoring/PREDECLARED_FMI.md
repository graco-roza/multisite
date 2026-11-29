# FMI climate version: rules fixed before the FMI fits

Written 2026-11-29 after the FMI extraction (`scripts/00c`, `00d`; `data/finland_fmi_breeding.csv.gz`) was started and before any fit used it.

1. **Why:** ERA5-Land has 11 km cells and no value for four island routes. The FMI 1 km daily grid (Finnish station observations) has complete coverage and finer detail. In a test year (2015) it correlated 0.99 with ERA5-Land across routes.
2. **What changes:** only temperature and rainfall. Both are the May-July mean temperature and total rainfall in a 3 km circle around the route centroid. Everything else (predictors, 3 km land cover, orders, metrics, budgets, validation, grouping schemes, seeds) is identical to the main analysis.
3. **Reporting:** the FMI fits are reported beside the ERA5 fits. The report's headline numbers use FMI, because it is the better climate source by resolution and coverage, which is decided here and not from results. ERA5 results stay as a sensitivity. Any response whose skill differs by more than 0.03, or whose top predictor changes, is listed as climate-source-sensitive.
4. **Not re-run with FMI:** the sampling-budget convergence and the land-cover radius sensitivity (the latter keeps ERA5 climate).
