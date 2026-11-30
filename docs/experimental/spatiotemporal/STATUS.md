# Status for the next reader (human or AI)

Branch `experimental/spatiotemporal-gdum`. Read this first, then the report of the latest phase. Updated 2026-11-30.

## Latest: Phase XIX (one joint model per dataset on all site-time pairs, q = 2)

[Report](phase19_joint_all_pairs/PHASE19_REPORT.md), [methods](phase19_joint_all_pairs/PHASE19_METHODS.md). The Phase VIII joint configuration fitted once per study (65 non-marine) on all spatial, temporal and mixed pairs (enumerated where the class has at most 30,000 pairs, sampled otherwise); in-sample, class-balanced, with an exact accounting of pair type, lag, geography and the four environmental predictors. Median in-sample explained share 50.5%, of which environment 6.0%. Held-out environmental gain (Phase XVI scores) is about 6% for spatial and mixed pairs and about 0 for temporal pairs. Only temperature has a consistent direction (more dissimilar with a larger temperature difference in 83-85% of studies); no predictor dominates the shares. Nothing in earlier phases was changed.

## Previous: Phase XVIII (accumulated environmental change and compensation among predictors, k = 2)

[Report](phase18_accumulated_change/PHASE18_REPORT.md), [methods](phase18_accumulated_change/PHASE18_METHODS.md). Annual (Phase XVII coefficients reused), five-year, ten-year and longest-window transitions; unpenalised in-sample fits; exact additive decomposition of fitted environmental contributions along observed trajectories (checked to 1e-14) with within- and between-predictor compensation. Gross change rises 0.33 to 0.42 with the interval while net change stays small; land cover change accumulates (about 3 times by the longest window), temperature drifts about +0.03 C per year. In-sample deviance explained rises with the interval only because rows per parameter fall (22, 6.8, 3.0); at least 10 rows per parameter it is flat. Fitted environmental contributions are 5-10% of gross change; compensation is about 54-72% of them and split about equally within and between predictors; where observed net change is smallest, opposing fitted contributions exceed it in 76-88% of studies but remain small. Temperature heterogeneity is associated with less homogenisation. Caveats: 16-38% of study-interval models have overflowing contributions (excluded from figures, kept in tables), 45-54% of response curves unsupported under joint support. Stopped at k = 2.

## Previous: Phase XVII extension (diagnostic response functions at k = 2)

[Report](phase17_compensation/PHASE17_RESPONSE_REPORT.md). Unpenalised, in-sample coefficient-based diagnostics of the frozen four-component dynamic model, 58 of 65 non-marine studies fitted (all converged), annual transitions, spatial order k = 2 only; no validation, importance, resampling or testing. Response functions are rebuilt from altered two-cell environmental configurations; contrasts are 25th to 75th percentile. Median associations are small (mostly under 0.005; largest: woody cover position +0.023 on gross homogenisation, human cover position -0.017 on gross differentiation; initial spread of all four variables lowers homogenisation), signs differ across studies and realms, 12.5% of contrasts are extreme fitted responses. In-sample deviance explained 0.38 to 0.52 (environment adds 0.11 to 0.19), unlike the held-out result. Higher orders deferred.

## Previous: Phase XVII (environmental drivers of compensating biodiversity change)

[Report](phase17_compensation/PHASE17_COMPENSATION_REPORT.md), [methods](phase17_compensation/PHASE17_METHODS.md), [predeclared protocol](phase17_compensation/PREDECLARED.md). 65 non-marine BioTIME studies (29 terrestrial, 36 freshwater; the Phase XVI split of 33 and 32 was a miscount, erratum added), frozen Phase VIII dynamic decomposition and regression. Gross homogenisation (0.176) and differentiation (0.164) per annual transition nearly cancel (|net| 0.0055, q = 2); 74% of studies keep mean within-combination compensation above 0.5 and the rest of the cancellation happens among configurations. No sampling-noise null yet. Environmental information is not validated: median held-out skill is negative for the four components, H, F, A and N (about -0.06 to -0.14), importance at or below zero for every variable; fitted contributions to H and F share a sign 58-64% of the time (C_env 0.33) but carry no held-out information. Robust to 1500 combinations, effort adjustment, no geography, held-site validation and all lags. H2, H3 and H4 not supported. Targeted rarefaction of eight studies leaves gross change at 92%.

## Previous: Phase XVI (BioTIME as it comes, 127 studies, for a later meta-analysis)

[Report](phase16_biotime_all/PHASE16_REPORT.md), [predeclared rules](phase16_biotime_all/PREDECLARED.md). Model frozen. Every BioTIME study with at least 3 years, 4 cells (0.25 degrees), 30 cell-years and 10 species since 2001, no rarefaction, repeated or non-repeated sites as they come; ERA5-Land climate, MODIS land cover (HadISST sea-surface temperature for open-sea cells) via Google Earth Engine. 116 studies fitted at q = 2, 7 not estimable (3 years), 4 model errors. Environment adds held-out skill for spatial and mixed change in about 72-74% of studies at q = 2 (median 0.038 and 0.036), none for temporal change (median 0.008; mean -0.001). Weak rank correlations with study descriptors; per-study table `results/meta_input_b300.csv` is the meta-analysis input. Rarefied and second-seed sensitivities not yet run. Phase XV is the narrower earlier subset (10 studies).

## Previous: Phase XV (BioTIME at cell level, annual climate and land cover, one joint model)

[Report](phase15_biotime_cells/PHASE15_REPORT.md), [predeclared rules](phase15_biotime_cells/PREDECLARED.md). Model frozen. 10 BioTIME studies (6 source databases), 0.5 degree cells, rarefied cell-year communities, ERA5-Land and MODIS land cover via Google Earth Engine. Predeclared rule for a general environmental effect (temporal and mixed skill interval above zero at q = 2 and 4) is **not met**: temporal skill is about zero (q = 2: -0.007, -0.047 to 0.011). Spatial skill is positive at q = 2 (0.099, 0.035 to 0.201; mixed 0.080) but driven largely by the Swedish birds and amphibians, and is not clear at q = 4 in two of three runs. Same pattern with a second rarefaction draw and pair budget 1500. Raw BioTIME stays outside the repository.

## Previous: Phase XIII pilot (annual climate, joint model)

[Report](phase13_environment_pilot/PHASE13_PILOT_REPORT.md), [predeclared rules](phase13_environment_pilot/PREDECLARED.md). A first small version on 27 multi-year resurvey regions (17 datasets; land, freshwater, marine) from the Blowes compilation, with annual temperature and precipitation (Open-Meteo ERA5 archive) or sea temperature (HadISST) and the Phase VIII joint model, held-out year blocks. No general climate effect: mean held-out skill is about zero (spatial and mixed) or slightly negative (temporal, -0.04 at q = 2, interval excludes zero); a few regions respond (Upper San Francisco Estuary macro-zooplankton, two Wild Bill plant regions). Phase XII also gained feasibility tables (coordinates, sampled years per region, environment feasibility). Land cover (MODIS MCD12Q1, ORNL service) was then added for 14 regions where it varies: no consistent gain over climate alone (mean gain about zero, temporal order 4 -0.11; a few Moore 2022 plant regions gain). Not done: human pressure, seasonal and lagged climate, order 6, dynamic components, meta-regression on extent and duration.

## Previous: Phase XII (Blowes et al. 2024 benchmark)

[Report](phase12_blowes_benchmark/PHASE12_BLOWES_REPORT.md), [methods](phase12_blowes_benchmark/PHASE12_METHODS.md), [predeclared rules](phase12_blowes_benchmark/PREDECLARED.md). Model frozen. The authors' empirical mandala is reproduced from their processed tables (271 differentiating, 247 homogenising, 7 unchanged of 525 regions; checklists lean homogenising). Community matrices could be rebuilt only for the Homogenisation resurveys and checklists (259 regions, 236 matching published regions); the rest of the 525 regions ship only as aggregated richness. Zeta recovers the approximate balance at orders 2, 3, 4 and 6, agrees with Whittaker beta on direction in 95% (q = 2) to 79% (q = 6) of regions where both detect change, and shows that Whittaker-stable regions carry large opposing gross changes (median about 0.21 each at q = 2). No environmental regression: the compilation has no predictors and none were downloaded. Zenodo refused scripted downloads; the GitHub repositories were used.

## Previous: Phase XI (independent benchmarks, partly done)

[Report](phase11_empirical_benchmarks/PHASE11_BENCHMARK_REPORT.md), [methods](phase11_empirical_benchmarks/PHASE11_METHODS.md), [predeclared rules](phase11_empirical_benchmarks/PREDECLARED.md). Model frozen; Phase VI-VIII code reused. Done: Magurran 2015 fish (DATRAS) and Wayman 2024 British birds (Dryad, saved by hand). Not done: Lindholm 2019 macrophytes, because Dryad refuses scripted downloads and the files were not obtained; the three files must be saved by hand and `ST11_DIR` pointed to them. Fish: the published homogenisation is not reproduced from current DATRAS (band similarity falls in all 12 variants) and ST-MS-GDUM finds rising spatial dissimilarity; temperature was substituted by HadISST and adds no held-out skill. Birds: the original regional partition is reproduced (97.9% exact as archived; the archive pairs period files by row position, 648 hectads out of order); ST-MS-GDUM recovers colonisation-driven homogenisation and the generalist share, not extirpation-driven differentiation, and regional change predictors have no held-out skill for the gain components. Raw data and row-level pair tables are not committed.

## Previous: Phase IX (Finnish fixed-route birds, 2007-2026)

First large empirical application: [report](phase9_bird_monitoring/PHASE9_BIRD_REPORT.md), [predeclared rules](phase9_bird_monitoring/PREDECLARED.md). It reuses the Phase VI-VIII code unchanged. Network-wide spatial dissimilarity rose slightly (clearly for relative abundance, not distinguishably from zero for incidence), matched annual changes are near zero, and homogenising and differentiating components cancel while local turnover is large. Spatial dissimilarity is predicted well, the temporal configuration is not. The sampling-budget rule was not met, the bird data are not redistributed (point `ST9_BIRDS` to them), and a preliminary pairwise run on the same data was seen before the predeclaration.

## Current direction (Phase VIII)

Start with [the Phase VIII report](phase8_dynamic_zeta/PHASE8_REPORT.md), [methods](phase8_dynamic_zeta/PHASE8_METHODS.md) and [predeclared criteria](phase8_dynamic_zeta/PREDECLARED.md). The original Phase VI joint model still describes spatial, local temporal and mixed combinations of any distinct observed site–time keys. Phase VIII separately integrates the Phase VII gain–loss accounting at arbitrary order on matched spatial sets. Incidence, absolute and relative abundance matched all defined ecopart pair components, with representative confirmation on the original 181-site Swedish fish extraction. The fully crossed incidence partition remains optional.

Statistical conclusions are narrower. The main incidence generator showed focal-driver recovery on most orders, while mean loss-differentiation skill at order six and all pure numerical-change component skills at order two were negative. The bounded projection fixed endpoint violations, with a trade-off in some component errors. Keep the independent and reconciled outputs together. Swedish lake fits now report environmental contributions with and without geographic position and distance. Moths remain descriptive. Detailed tables under Phase VIII's ignored raw directory are regenerated by its scripts. Seeds 831000+, 833000+, and 851000+ used in Phase VIII are spent for confirmation purposes.

## Archived Phase VII direction

The model is diagnostic. It is not asked to transfer to unseen latitudes, and extrapolation is a stated limitation. The targets are:
- spatial: turnover and nestedness of pair dissimilarity;
- temporal: loss and gain (Legendre 2019);
- spatiotemporal: the change in Sørensen dissimilarity split into loss/gain x homogenisation/differentiation (Tatsumi et al. 2021), and a derived turnover/nestedness x loss/gain table.

Expansion, contraction and redistribution (Phases III-VI) are archived, not deleted, and are no longer targets.

Start with [`phase7_dynamic_components/PHASE7_REPORT.md`](phase7_dynamic_components/PHASE7_REPORT.md). Expectations written before the confirmation runs are in `PREDECLARED.md` in the same folder.

## Result in one paragraph

On 100 fresh panels per setting, the true driver ranks first in 87-100% of panels for loss, gain and the four Tatsumi parts, and no predictor leads with no driver. In the older Phase V generator, loss homogenisation and temporal loss are recovered at effects 1 and 2, but turnover loss and nestedness loss are not recovered at any effect. Lake results are in the report.

## Open problems

- The Phase VII lake baseline omitted geographical distance. The Phase VIII adjustment is predictive and does not resolve causal attribution.
- Phase VIII tested correlated predictors, orders above pairs, and abundance. Higher-order saturation and weak pure numerical predictor recovery remain limitations.
- Seeds 510001+, 520001+ and 525001+ are spent as confirmation seeds. Use new seeds for further development.

## Phases

| Folder | Content |
|---|---|
| `phase2`, `phase3` | Earlier decompositions and order diagnostics |
| `phase4_swedish_lakes`, `phase4b_annual_metacommunities` | Lake data and annual metacommunity simulations |
| `phase5_model` | Pairwise design, ridge models, validation, archives loader |
| `phase6_joint_model` | Joint site-time dissimilarity model (`PHASE6_JOINT_REPORT.md`) |
| `phase7_dynamic_components` | Pairwise dynamic components |
| `phase8_dynamic_zeta` | Higher-order incidence and abundance dynamics, joint model integration and geography |
| `phase9_bird_monitoring` | Finnish fixed-route bird survey application |

## Large files

Replicate-level tables are no longer tracked. Summaries are: `results/confirmation_*.csv`, `lake_*.csv`, `tests.csv`. To rebuild the raw tables, run from the repository root with `ecopart` installed:

```sh
Rscript docs/experimental/spatiotemporal/phase7_dynamic_components/scripts/02_recovery.R
Rscript docs/experimental/spatiotemporal/phase7_dynamic_components/scripts/03_hard.R
Rscript docs/experimental/spatiotemporal/phase7_dynamic_components/scripts/05_lakes.R
Rscript docs/experimental/spatiotemporal/phase7_dynamic_components/scripts/06_summarise.R
```

Earlier phases and the first Phase 7 push still contain large result files in history. Do not add more.
