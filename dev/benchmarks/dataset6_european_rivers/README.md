# Dataset 6 benchmark (work in progress)

Data are kept outside the repository; set `BENCH_DATA` to the folder holding `dataset6_european_river_invertebrates/` and `dataset7_tream_bagit/` (see `DATA_MANIFEST.csv` for checksums).

1. `01_link_and_coverage.R`: links the figshare site-years to the TREAM community; `results/basin_coverage.csv`.
2. `02_reproduce_beta.R`: reproduces the published basin Bray-Curtis at three taxonomic resolutions; `results/beta_reproduction_*.csv`.
3. `03_fit_package_model.R`: fits the package's pairwise model (lambda = 0, in sample) per fully covered basin; `results/package_model_*.csv`.

4. `04_pooled_model.R`: one European model (combinations within basins, equal weights) for adjacent, annual, five-year and ten-year intervals: decomposition, model, response curves, contributions, compensation and figures.
5. `05_compare_published.R`: descriptive comparison with the published per-basin trends and stress gradients; `results/published_pattern_reproduction.csv`.

Results are summarised in `REPORT.md` and `results/benchmark_agreement.csv`. Combination-level files and cached objects are not committed; rerun script 04 to recreate them.
