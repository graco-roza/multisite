# MS-GDUM order feasibility integration and measurements

The public `zeta_order_information()` extends the existing analytical implementation. With environmental predictors and an abundance or incidence response, `summary(info)` returns the compositional, environmental and feasible maxima, the recommended subset of orders 2, 3 and the maximum feasible order, and the full planning table. `plot_order_feasibility(info)` and `plot(info, type = "feasibility")` use the same plotting method. The composed diagnostic fits zero regressions. Descriptive component profiles and ecology-only calls retain their analytical outputs.

The supplied rule for compositional evidence, supported-gradient Gaussian forecasts, exact enumeration, and order selection is retained. The model path is additive MS-GDUM with linear position and zero ridge. The memory estimate now accounts for the prepared response, trials and sampling weights, and uses the same dense versus compact representation decision as fitting. Dense plans include the model matrix. Compact plans include cached pairwise spread and site-level position tables. Geographic plans also include the site distance matrix. The memory check still compares the specified budget with minimum storage. Peak resident memory can be substantially higher.

## Native limits

The [boundary tests](boundaries.csv) check the existing package guard immediately below and above its product limit at six orders. Public exact enumeration enforces that limit. The compiled random sampler uses signed integer dimensions. On this 64-bit build, the native sampler at the maximum signed row count reached the controlled R allocation limit, while one row above it failed as an invalid extent. Separately, a compact ALTREP integer matrix with 2,147,483,648 cells could be addressed. This tests R's matrix representation without materializing the full matrix. It does not establish that the package's fitting pipeline supports matrices of that size. The planner retains the conservative product limit used by the package.

## Measured peak memory

Each measurement ran a fresh public `msgdum()` fit with linear position and zero ridge. macOS `time -l` recorded the process peak RSS. The table shows medians of two runs per case. The baseline uses the same simulation and package setup without fitting. See [fit measurements](fit-memory.csv) and [the summary](fit-memory-summary.csv).

| Sites | Predictors | Order | Groups | Design | Minimum payload (MiB) | Peak RSS (MiB) |
|---:|---:|---:|---:|---|---:|---:|
| 80 | 2 | 3 | 82,160 exact | Dense | 8.5 | 206.7 |
| 180 | 10 | 3 | 100,000 | Dense | 34.7 | 329.0 |
| 180 | 10 | 8 | 100,000 | Dense | 36.6 | 367.6 |
| 180 | 10 | 3 | 1,000,000 | Compact | 38.0 | 403.3 |
| 180 | 10 | 8 | 1,000,000 | Compact | 57.1 | 380.8 |

The minimum payload accounts for selected live arrays. Peak RSS includes the R session and allocations during sampling, design construction and optimisation. The design switch makes one linear extrapolation across all budgets unsuitable. These measurements do not impose a new sampling cap.

## Simulation handoff

The [original analytical maxima](original-analytical-maxima.csv) and [screening counts](original-analytical-order-counts.csv) preserve the earlier calibration cohort's order selection before applying planning. The resumed workflow keeps that checkpoint, records the new compositional and feasible maxima separately, and exports per-order status, reason and inclusion counts. It reuses regression fit checkpoints only where the community, order, budget and verification stream match. The new recommended supported budget comes from the planner itself. Comparator pilots share its combination seed.

### Calibration planning snapshot

All 240 existing calibration communities were screened using a 16 GiB minimum-storage budget. Their original compositional maxima ranged from order 4 to 39. The feasible maxima ranged from 4 to 31. The feasibility screen moved the maximum down for 121 communities, with 120 original maxima excluded by the supported index limit and one by unresolved environmental pilots. Every community retained feasible orders two and three.

Across all 21,631 orders examined, 2,123 were feasible, 235 exceeded the supported index limit, 19,272 had unresolved compositional evidence and one had unresolved environmental precision. No examined budget was rejected solely by the minimum-storage check. Counts for orders outside the structural range and counts for feasible orders omitted from the requested three-order subset are also in the [per-order exclusion table](planning-snapshot/order-exclusion-counts.csv). The [community maxima](planning-snapshot/maximum-order-comparison.csv) preserve the earlier analytical maximum alongside the new compositional, environmental and feasible maxima. The planner recorded zero model fits across 2,359 environmental diagnostics.

The resumed verification had completed 18 fit conditions at this snapshot. Numerical calibration and independent validation are still running or queued. A feasible result records a resolved forecast within the supported storage bounds. Numerical verification and predictive performance are assessed separately.

### Run stopped on 15 December 2026

The resumed calibration was stopped with 497 of 720 conditions checkpointed. The [stopped-calibration archive](stopped-calibration/README.md) contains the results, reference failures, timing and saved checkpoints. No calibration was frozen and independent validation had not started.
