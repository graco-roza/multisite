# Dataset 7 (TREAM) benchmark

Data are kept outside the repository (`BENCH_DATA`; see `../dataset6_european_rivers/DATA_MANIFEST.csv` for the TREAM files and checksums).

1. `01_reproduce_published.R`: richness and abundance trends and driver associations (descriptive); `results/published_*_reproduction.csv`.
2. `02_pooled_models.R`: pooled models (combinations within studies, equal weights) for adjacent, annual, five-year and ten-year intervals on all sites, annual and five-year on the sites not in Dataset 6, and annual without Denmark.

Expectations: `BENCHMARK_EXPECTATIONS.md`. Results: `REPORT.md`, `results/benchmark_agreement.csv`, `results/figures/`.
