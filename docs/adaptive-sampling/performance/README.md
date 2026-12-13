# Adaptive environmental sampling performance

The adaptive sampler retains the original site standardisation, group position and spread features, and root-mean-square Euclidean tolerance. The revised implementation streams uniform pilots, reuses exact nearest configurations when retaining distance statistics, and builds the transformed design in batches for numerical rank, condition and independent audit calculations. The final fixed-size uniform sample uses an independent seed.

## Profile of commit `7075109`

On an Apple Silicon Mac with R 4.6.1 and one BLAS thread, a raw-neighbour test used 203 MiB peak resident memory with 150,000 sampled configurations and 500 references in 17 dimensions. An operating-system sample of the original EPA workers placed them inside the exact RANN k-d tree search. The original EPA process stopped after 7,870 elapsed seconds with R's 16 GiB vector heap limit and produced no final budgets. The heap limit and resident memory are different measurements.

Separate process-level measurements isolated the uniqueness state and the transformed diagnostic. For triplet sampling, the revised compact rank index uses one bit per possible rank and a block count index. It chooses uniformly among the surviving ranks. At other population sizes the implementation still uses sparse or dense Fisher–Yates state, or tracks unique sets for populations outside the rank range. Large sparse states can still grow with the number drawn. For some populations, fixed seeds now give different draws from earlier versions. Within a version the stream is reproducible and independent of batch sizes.

| Workload | Original time (s) | Revised time (s) | Original peak RSS (MiB) | Revised peak RSS (MiB) |
|---|---:|---:|---:|---:|
| Draw two million distinct triplets in 100,000-row batches | 1.15 | 1.12 | 223 | 139 |
| Transformed diagnostic at 500,000 groups | 3.14 | 3.05 | 1,608 | 343 |
| Linear-position model fit at 500,000 groups | 5.30 | 5.27 | 1,318 | 1,318 |
| Linear-position model fit at 1.5 million groups | 17.31 | 12.77 | 2,623 | 591 |
| Full 100-site adaptive benchmark | 10.34 | 8.90 | 1,062 | 823 |

The transformed diagnostic factors each design block with QR, stacks only the small factors, and calculates singular values from the result. This retains the numerical rank and condition convention of the full design. Ordinary additive fits use a compact design when a reusable site-pair table is smaller than the full group design. The loss, gradient and predictions are evaluated from the same site and pair contributions without storing a feature row per group. Compact and dense fits matched on predictions, coefficients and calibration in regression tests. Tiny differences at tied predictions can affect rank correlations. The model still retains group indices and response vectors, and advanced diagnostics that request the full design can use more memory. Parallel pilot workers each keep their own combination stream, reference index and current batch, plus copies of the site predictors and distances. Their peak memory can therefore exceed the serial benchmark.

## Search benchmark

All methods used the same deterministic configuration batches and fixed references at each dimension and budget. The configuration generator uses three latent axes with independent noise and includes a separated group of reference points. Timings include generation and search. Peak RSS is measured on each R process. Only the whole-sample reference method assembles all the sampled configurations.

All binary indicators matched the exact full-space results across 7, 17 and 39 dimensions and 10,000 to 1 million groups. All methods that return nearest distances agreed within `1e-10`. Separate tests cover independent normal draws, correlated clusters, duplicates, rank deficiency, constant coordinates and points at the tolerance boundary.

At one million groups in 17 dimensions, PCA with three axes was the fastest coverage-only search at 0.98 seconds and 149 MiB, compared with 1.43 seconds for streamed full-space radius search. The adaptive pilot uses the three-axis index for the binary reference search in higher-dimensional spaces. It prunes candidates using an orthogonal projection and tests all remaining candidates in the original metric. For exact audit distances, streamed search with previously matched configurations took 1.86 seconds and 153 MiB, compared with 2.13 seconds and 151 MiB for ordinary streaming and 2.81 seconds and 885 MiB for the whole-sample search. These are measurements on these synthetic configurations, and the fastest search can depend on the environmental geometry.

[Benchmark values](benchmark-results.csv) · [Runtime and memory figure](benchmark.png) · [Isolated profile values](profile-results.csv)

## Ecological benchmark

On the 100 simulated sites, the original and revised implementations produced the same seeded combination matrices, stopping results, site participation, and coverage at every checkpoint. The selected budgets were 4,950, 161,700 and 53,334 at orders 2, 3 and 6. The first two were complete enumerations. The fresh order-six audit covered 100% of its 500 audit configurations. Exact-distance summaries and transformed design diagnostics agreed within numerical tolerance.

[Selected budgets and audits](ecological-summary.csv) · [Repetition-level checkpoints](ecological-checkpoints.csv) · [Coverage figure](ecological-coverage.png)

## Reproduction

Run from the repository root with baseline `7075109` and the revised package installed in separate R libraries. On macOS, `/usr/bin/time -l` reports process peak RSS.

```sh
R_LIBS=/path/to/baseline /usr/bin/time -l Rscript docs/adaptive-sampling/performance/profile.R ecological /tmp/original.rds
R_LIBS=/path/to/revised /usr/bin/time -l Rscript docs/adaptive-sampling/performance/profile.R ecological /tmp/revised.rds
Rscript docs/adaptive-sampling/performance/compare.R /tmp/original.rds /tmp/revised.rds
R_LIBS=/path/to/revised python3 docs/adaptive-sampling/performance/run.py
R_LIBS=/path/to/revised Rscript docs/adaptive-sampling/performance/figures.R /tmp/revised.rds
```

The other isolated profile modes are `load`, `sets`, `raw`, `design` `fit` and `fit-large`. Benchmark comparisons control BLAS threads with `VECLIB_MAXIMUM_THREADS=1` on macOS and `OPENBLAS_NUM_THREADS=1` with OpenBLAS.

To run just the uncapped EPA coverage diagnostic and record peak RSS across the parent and its two workers:

```sh
mkdir -p /tmp/multisite-epa
python3 docs/adaptive-sampling/performance/measure-job.py /tmp/multisite-epa/coverage \
  Rscript docs/adaptive-sampling/performance/epa-coverage.R /tmp/multisite-epa
```

The diagnostic writes its runtime, coverage audit and checkpoints before the modelling workflow can start. `docs/environmental-modelling/run-uncapped.R` accepts its completed `design.rds`.

[Measured EPA coverage results](epa/README.md).
