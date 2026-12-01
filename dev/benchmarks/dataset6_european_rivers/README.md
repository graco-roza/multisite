# Dataset 6 benchmark (work in progress)

Data are kept outside the repository; set `BENCH_DATA` to the folder holding `dataset6_european_river_invertebrates/` and `dataset7_tream_bagit/` (see `DATA_MANIFEST.csv` for checksums).

1. `01_link_and_coverage.R`: links the figshare site-years to the TREAM community; `results/basin_coverage.csv`.
2. `02_reproduce_beta.R`: reproduces the published basin Bray-Curtis at three taxonomic resolutions; `results/beta_reproduction_*.csv`.
3. `03_fit_package_model.R`: fits the package's pairwise model (lambda = 0, in sample) per fully covered basin; `results/package_model_*.csv`.

Status: the four-component decomposition and environmental-contribution steps of the benchmark plan are not implemented in the package yet.
