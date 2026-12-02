# TREAM case study: local stagnation and regional reorganisation (extends Haase et al. 2023, Nature 620:582)

Hypothesis 1: stagnation in local biodiversity recovery does not necessarily imply regional compositional stability.
This first analysis is strictly descriptive: no tests, meta-analysis, environmental attribution or higher-order (q > 2) analysis.

## Run
```
Rscript dev/case_studies/tream_haase2023/01_metrics.R     # all programmes -> results/*.csv
Rscript dev/case_studies/tream_haase2023/02_summary.R     # pre/post-2010 tables
Rscript dev/case_studies/tream_haase2023/03_figures.R     # one figure per programme
```
Data: `benchmark_data/dataset7_tream_bagit` (Welti et al. 2024), not committed. Same family-level community as `dev/benchmarks/dataset7_tream` (family, or group when the family is blank; abundances summed per site and year; two duplicated locations removed), but without the covariate filter and without the 5-site minimum, so all 48 programmes (`study_id`) are included and each is analysed on its own.

## Definitions
* **Programme**: one `study_id`, analysed independently. Combinations of sites are formed only within a programme. `zeta_lczd()` is on `codex/phase5-gdum-inference`; `R/conditional_zeta.R`, `src/conditional_zeta.cpp`, their man pages and exports were brought onto this branch unchanged for it.
* **Local metrics**: mean family richness and mean total abundance per site and year.
* **Spatial dissimilarity (order 2)**, per year, averaged over site pairs:
  * incidence: `1 - normalised zeta` (zeta_2 divided by mean richness of the two sites; this is the Sorensen form);
  * relative abundance: computed with `zeta_lczd(x, k = 2, type = "relative")` (exact order-2 relative-abundance dissimilarity of the sites sampled that year). `dissim_relative` is the mean of its `expected_dissimilarity` (the mean dissimilarity of a site to the others, averaged over sites, equal to the mean over all pairs). `lczd_max` is the largest local contribution (`LCZD`, which sums to 1 over sites; 1/n if all sites contribute equally) and `lczd_cv` the spread of `relative_distinctiveness` (n x LCZD) among sites, so both describe how unevenly sites contribute to the regional dissimilarity.
* **Gross homogenisation H, gross differentiation F, net change N = F - H, gross A = F + H, compensation (cancelled share) C = (A - |N|) / A**, from `st_transitions()` and `st_decompose()` (exact four-part accounting, q = 2). Incidence is the main version; the relative-abundance version is also in the tables (`metric` column).
* **Windows**: for each programme the pre window is `2010 - w` to 2009 and the post window is 2010 to `2009 + w`, with `w = min(10, years of record before 2010, years of record from 2010)`. A programme is compared only if it was sampled in both windows.
* **Consistent sites**: `core` = sites sampled in at least one year of each window; every pre/post comparison uses core sites (`all` = every site of the programme is also tabulated and drawn lightly in the figures). Site pairs are one fixed list per programme (all pairs; a reproducible 50,000-pair subset if more); a year uses the pairs whose two sites were both sampled.
* **Change windows**: `prepost_change_allpairs.csv` uses every pair of sampled dates inside the window (up to 2,000 site combinations per pair of dates; all of them when fewer); `prepost_change_lag1.csv` uses only consecutive-year transitions inside the window. Trajectories use consecutive-year transitions (`annual_change_lag1.csv`), plotted at the later year.

## Outputs (`results/`)
`coverage_table.csv` (sites, years, windows, core sites, metric status and notes per programme), `annual_local.csv`, `annual_spatial.csv`, `annual_change_lag1.csv`, `window_change_allpairs.csv`, `prepost_local_spatial.csv`, `prepost_change_allpairs.csv`, `prepost_change_lag1.csv`, `prepost_sampling_effort.csv`, `prepost_one_row_per_programme.csv`; `figures/trajectory_<programme>.png` (2010 dashed).

## Coverage
48 programmes. Local pre/post comparison: 39. Spatial dissimilarity calculable: 41 (34 compared pre/post). Regional change (H, F, N, C) compared pre/post: 29; trajectory only: 12. 1 programme has no community records (the blank-`study_id` sites), 6 have one site (no pair of sites), 8 were not sampled on both sides of 2010 or share no site across windows. Details and reasons are in `coverage_table.csv`.

## Descriptive result (29 programmes with a pre/post comparison of regional change)
* Gross change stays large after 2010 (A between 0.27 and 0.63, median 0.40) and 96% (median) of it cancels, so net change is small; the pre and post ranges of A are similar.
* Local richness rose in 20 and abundance in 16 programmes (median relative change +3% and +2%). Spatial incidence dissimilarity fell in 18 of 29 (20 of 34 with a spatial comparison); net change N was negative after 2010 in 17 of 29, and its sign differed between windows in 17.
* Among the 13 programmes whose local richness changed by less than 5% (an illustrative cut, not a test), median gross change after 2010 is 0.38 and the change in dissimilarity ranges from -0.08 to +0.03, so regional reorganisation continues alongside local stagnation but its direction is not uniform.

## Data limitations
* Family-level aggregation (taxonomic resolution differs among and within programmes); richness is family richness. Denmark's genus-to-species switch could affect change in other resolutions.
* Annual site-year values sum multiple sampling dates within a year; seasons and methods differ among programmes and are not harmonised.
* Programmes are not comparable in sites, years, taxa or method; they are described, not pooled. Small programmes (2 to 12 sites) give few combinations and noisy values; no programme was excluded for size.
* Sampling is uneven: years vary in the number of sites sampled and pairs available (`pairs` in `annual_spatial.csv`, `prepost_sampling_effort.csv`). Early years of several programmes have few pairs and noisy values.
* Core sites are those sampled in both windows, so pre/post tables use fewer sites than the full programme; the all-site trajectories are in the CSVs.
* Windows are programme-specific (up to 10 years each side; shorter when the record is short), so the mean lag between dates differs among programmes; it is reported (`mean_lag`) in the change tables.
* Combinations are subsampled above 2,000 per pair of dates (change) and 50,000 pairs (spatial), with fixed seeds.
* The nulls used in the benchmarks are not applied here; with random sampling alone, gross change and cancellation are already high (see `dev/benchmarks/NULL_REPORT.md`), so absolute levels of A and C should not be read as evidence of ecological turnover without a reference.

## Slopes and local-versus-regional scatterplots (`04_consistent_sites.R`, `05_slopes_summary.R`)
* **Slope**: least-squares slope of the annual means on year inside each window (pre and post 2010), for local richness (families per year), local log total abundance (proportional change per year), incidence dissimilarity and relative-abundance dissimilarity (per year). It needs at least 3 sampled years in the window, otherwise it is `NA`. Descriptive only: no standard errors, tests or pooling. `slopes_long.csv` has every slope with its number of years, window mean and relative slope.
* **Core** sites (main): sampled in at least one year of each window. **Consistent** sites (sensitivity): sampled in at least 75% of the programme's sampled years in each window. The 75% threshold is a choice made for this check (`CONSIST` in the script). Annual metrics, slopes and the all-pairs change are recomputed for this set (`consistent_*.csv`).
* **`results/programme_summary.csv`**: one row per programme (48) with coverage (sites, site-years, years, windows, core and consistent sites, status and notes), the 4 slopes before and after 2010 for both site sets (`slope_<metric>_<window>_<set>`, `slope_richness_pct_*`, `years_*`), and the all-pairs change in each window for both sets and both abundance treatments (`change_<H|F|N|A|K|C|mean_lag|combinations>_<inc|rel>_<pre|post>_<core|consistent>`; K is the cancelled amount and C the compensation, the cancelled share of gross change).
* **Figures**: `figures/scatter_post_slopes_vs_gross_core.png` and `..._consistent.png`: post-2010 local richness and log abundance slopes against post-2010 gross change (H + F, incidence), point size = number of sites, label = programme.
* Descriptive reading (29 programmes with core-site comparison; 23 with consistent sites): the median richness slope was about +0.28 families per year before 2010 and about -0.02 after; after 2010 richness slopes were positive in 15 of 29 programmes and log abundance slopes in 11, while gross change was 0.27 to 0.63 (median 0.40) with 96% (median) cancelled. The consistent-site check gives the same picture (richness slopes positive in 11 of 23, gross median 0.41). The correlation between the post richness slope and gross change is about -0.1; this is a description of the cloud, not a test.
