# Matched predictive benchmark for MS-GDUM

This analysis runs outside the package. It uses the regression implementations in multisite at commit `28c9267`.

## Data

| Dataset | Independent sites | Taxa | Response |
| --- | ---: | ---: | --- |
| EPA NLA 2017 benthic macroinvertebrates | 1,077 | 558 | Site-normalised counts |
| `gdm::southwest` plants | 94 | 974 | Incidence |
| `vegan::dune` meadow plants | 20 | 30 | Recorded ordinal cover scores |
| TERN AusPlots Rangelands | 441 | 2,129 | Measured percentage cover, one visit per physical plot |

EPA uses all 19 quantitative predictors from the packaged data. Ecoregion remains categorical and is excluded from the common continuous-spline comparison. Prespecified transforms use `log1p` on right-tailed nonnegative predictors and inverse hyperbolic sine on ANC and elevation at scales of 100 original units. Values missing in either partition use the training-site median. Training partitions select eligible predictors and determine regression scaling, boundaries and spline knots. The analysis uses the same rules inside the nested tuning split.

Southwest coordinates and ten predictors are joined to the occurrence matrix by site ID. Conflicting site records and misalignment are fatal. Dune uses A1 and numerical scores for ordered moisture and manure categories. No common geographic term is fitted because the dataset lacks coordinates. Dune can evaluate orders 2, 3 and 5 with six held-out sites. It cannot evaluate order 8 with a 70:30 split.

The AusPlots archive links percent-cover observations and environmental variables by survey visit. The first available visit per physical plot is retained to prevent different visits from appearing on both sides of a split. The larger GDM study on the same survey programme reported 34% explained deviance for a 531-site model. That number is historical model fit from a different cohort and predictor set. The benchmark reports its own predictive estimates for the 2016 archived subset. [AusPlots data](https://doi.org/10.4227/05/57C92730DBC06), [published GDM study](https://doi.org/10.1111/1365-2664.13814).

Other sources are the [official gdm documentation](https://mfitzpatrick.al.umces.edu/gdm/), [vegan dune documentation](https://cran.r-project.org/web/packages/vegan/refman/vegan.html) and the [EPA National Lakes Assessment archive](https://doi.org/10.23719/1529585). Input tables remain at their original sources.

## Matched evaluation

A fixed seed creates 30 repeated random 70:30 site splits per dataset. All orders use the same site splits and all competing models use identical training groups, validation groups, uniform weights and responses within each split. The ordered site group matrices have SHA-256 fingerprints. When coordinates are present all models use the same great-circle distance. For orders above two the geographic term uses the mean distance across pairs. The conventional GDM pair table supplies that same distance through the two Euclidean endpoints expected by its engine.

For incidence, each response is one minus shared richness divided by mean richness of the group. At order two this equals Sørensen dissimilarity. Abundance models use one minus the sum of species-wise minimum relative abundances. At order two this equals Bray–Curtis on site-normalised cover or counts. Coherent component fits predict total, occupancy-associated dissimilarity and abundance heterogeneity for the abundance datasets.

All pairs are enumerated, so each of the 30 pairwise budget outcomes is known exactly. There is no sampled accumulation curve for exact pairwise folds. At higher orders, 30 independent adaptive paths in the first split establish a separate pilot budget for training and validation within each dataset and order. The second and third splits can supply a backup budget if earlier pilot audits fall short. The remaining splits reuse a pilot budget only if a fresh uniform sample covers at least 95% of an independent audit and represents every site. A failed transfer triggers the original 30-path uncapped search with a separate random stream. Previously completed per-split adaptive checkpoints are retained. The audit table identifies how each budget was selected and records failed transfers separately. Stopping references contain 10,000 groups. Independent audit references contain 20,000 groups. Training and validation use separate random streams and the final draws are fresh uniform samples. The only maximum is native R integer indexing for the set matrix or the combination population size. An independent audit below 95% is reported separately from stopping status. Coverage calculations use memory-bounded batches of the same uniform draw. Batch size limits temporary matrices and does not limit the sampling budget. Log messages report the budget and coverage at each adaptive checkpoint. For large, high-dimensional batches, exact spatial queries use a full orthogonal rotation. The distances used in the audit are recomputed in the original coordinates. The stopping reference only needs to know whether a group is within tolerance, so it uses exact radius queries and skips groups already covered.

Conventional GDM is fitted at order two. MS-GDM uses the spread-only version of the same model engine as MS-GDUM. MS-GDUM adds the environmental position terms. The random forest and boosted regression trees use mean position, mean pairwise environmental spread and the same geographic predictor. Tuning compares three prespecified configurations on a disjoint inner site split within the outer training pool. EPA sensitivity fits compare nutrients only with the full predictor set, relax spread coefficient constraints in an analysis-only fit, and compare the default ridge penalty with two fixed penalties tenfold below and above it.

Deviance uses fractional-binomial deviance on the same response and equal combination weights for all models, with training mean dissimilarity as their common null. Cross-validated R² uses the ratio of squared errors to squared errors from the same training mean. Calibration regresses observed on fitted dissimilarity within each validation split. Split summaries are descriptive because the splits reuse sites. Constant predictions can yield undefined correlations and slopes. GDM and the tree implementations do not expose a directly comparable convergence flag. The package optimiser flags are reported where available.

Matched outer-fold differences can distinguish limited measured predictors from restrictions of the tested models. The residual prediction error alone cannot identify intrinsic ecological variability. Independent temporal or field replicates would be required to separate ecological variability and measurement error from omitted environmental effects.

## Reproduce

Install the analysis dependencies `gdm`, `vegan`, `xgboost`, `ranger`, `digest` and `ggplot2`. From the repository root, run the checkpointed scripts. They use the package's dependencies as well as a local installation of multisite at the pinned commit.

```sh
sh docs/predictive-benchmark/run-local.sh dune /path/to/benchmark/dune
sh docs/predictive-benchmark/run-local.sh southwest /path/to/benchmark/southwest
sh docs/predictive-benchmark/run-local.sh ausplots /path/to/benchmark/ausplots
sh docs/predictive-benchmark/run-local.sh epa /path/to/benchmark/epa
Rscript docs/predictive-benchmark/report.R /path/to/benchmark /path/to/report
sh docs/predictive-benchmark/archive.sh /path/to/benchmark
```

The optional third and fourth shell arguments select concurrent splits and worker processes per adaptive sampler on POSIX. The runner retains the actual ordered group matrices and unrounded predictions locally in separate RDS checkpoints. It reuses complete checkpoints on restart. The reporter records fold-level metrics, errors, calibration bins, coverage histories, audit results and selection distributions. Predictor importance and environmental response diagnostics describe the first prespecified split. Curves average predictions over measured contrasts and describe associations.

The archive command requires all 450 planned dataset, order and split results with every comparator present. For large fits, `BENCHMARK_STAGE=native` records the MS-GDM, MS-GDUM and conventional GDM scores before the machine-learning fits. A subsequent full run reuses those checkpoints. `BENCHMARK_SPLITS` accepts a comma-delimited list of split numbers to run first without changing the precomputed partitions.

## EPA full-data order-3 diagnostic

A separate full-data analysis measures how in-sample deviance changes as one nested draw grows from 20% to 80% environmental coverage. [Results and reproduction instructions](results/epa-order3-coverage/README.md).

## Sampling recovery in simulated communities

A separate comparison uses simulated communities to assess which sampling designs and budgets stabilise fitted effects and how closely they recover known parameters. [Results and reproduction instructions](results/simulated-sampling-budget/README.md).
