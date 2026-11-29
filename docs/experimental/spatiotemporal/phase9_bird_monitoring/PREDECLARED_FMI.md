# FMI climate version: rules fixed before the FMI fits

Written 2026-11-29 after the FMI extraction (`scripts/00c`, `00d`; `data/finland_fmi_breeding.csv.gz`) was started and before any fit used it.

1. **Why:** ERA5-Land has 11 km cells and no value for four island routes. The FMI 1 km daily grid (Finnish station observations) has complete coverage and finer detail. In a test year (2015) it correlated 0.99 with ERA5-Land across routes.
2. **What changes:** only temperature and rainfall. Both are the May-July mean temperature and total rainfall in a 3 km circle around the route centroid. Everything else (predictors, 3 km land cover, orders, metrics, budgets, validation, grouping schemes, seeds) is identical to the main analysis.
3. **Reporting:** FMI is the only climate source in the Phase IX results. The ERA5 fits made on the way (all 4,767 surveys) are discarded, not reported, and no ERA5-versus-FMI comparison is made. The earlier pushed ERA5 version, which dropped 119 surveys, is replaced.
4. **Not repeated:** the sampling-budget convergence, which was run on the earlier version. The land-cover radius sensitivity is rerun with FMI climate.
