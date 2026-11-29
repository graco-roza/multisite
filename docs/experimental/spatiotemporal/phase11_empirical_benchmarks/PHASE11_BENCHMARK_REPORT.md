# Phase XI. Independent empirical validation of ST-MS-GDUM

Branch `experimental/spatiotemporal-gdum`, after commit c686643. The model is frozen; Phase VI-VIII code is reused unchanged. Rules and published expectations: [PREDECLARED.md](PREDECLARED.md). Methods: [PHASE11_METHODS.md](PHASE11_METHODS.md). Figures: `figures/fig01`-`fig10` (PDF and PNG).

## Headline

- **Completed:** dataset A (marine fish) and dataset B (British birds). **Not done:** dataset C (boreal lake macrophytes). Dryad refuses scripted downloads (HTTP 401/403 and a bot check that I did not work around). Dataset B was saved by hand by the user; dataset C's three files were not obtained, so nothing is fitted for it.
- **The accounting is mathematically sound on real data.** The four-part change equals the change in dissimilarity to 1e-15 for every contrast in both datasets, and all signs hold (loss_hom <= 0, gain_hom <= 0, loss_dif >= 0, gain_dif >= 0).
- **Fish: the published homogenisation was not reproduced.** Using current DATRAS data and the paper's own method, the similarity between latitude bands falls over 1985-2013 (the paper reports a rise, r2 = 0.42). ST-MS-GDUM agrees with my reproduction, not with the paper: spatial dissimilarity between rectangles rises about 0.03-0.05 per decade at every order and for relative abundance. The environmental model gains skill from depth, not from temperature.
- **Birds: the original analysis is reproduced and ST-MS-GDUM recovers part of its conclusions.** Colonisation drives homogenisation and generalists contribute disproportionately to it. Extirpation does not drive differentiation. Regional climate and land-cover change have no held-out skill for the gain components.
- **No claim of environmental recovery is supported.** Held-out gains from regional change predictors are at or below zero for gains and the total; for fish, sea temperature has small or negative importance in the dynamic components.

## A. Marine fish (Magurran et al. 2015)

### Data
DATRAS Scottish West Coast groundfish survey, quarter 1, 1985-2013: SWC-IBTS for 1985-2010 and the same survey under the code SCOWCGFS for 2011-2013 (the old code returns nothing after 2010). 1,748 hauls; 1992 and 1995 dropped as in the paper; valid hauls only. The 35 rectangles are not listed in the paper's text. The rule "sampled in at least 20 years" gives exactly 35 (a gap separates 20 from 19) and nine 30-minute latitude bands, as in the paper, but I cannot confirm it matches their Supplementary Figure 1. The 35 rectangles hold 145 taxa (paper: 131), a sign that the current DATRAS release differs from the 2014 download. CPUE is individuals per 1-h tow. A taxon missing from a valid catch is absent; a rectangle-year without a haul is unobserved. Manifests with hashes and access dates are in `data_manifest/`.

**Temperature substitute.** DATRAS carries no temperature for this survey (SurTemp and BotTemp are -9 in every haul), and the original series (ICES oceanography, depth < 10 m) is not reachable from it. I used Met Office HadISST (1-degree, January-March mean) instead. It is a declared substitute, so the temperature parts of the reproduction are only approximate.

### A. Reproduction of the original result
| Quantity | Published | Reproduced here |
|---|---|---|
| Taxa in the 35 rectangles | 131 | 145 |
| Mean local richness (rarefied) | 21.5 | 30.3 |
| Richness trend | r2 0.005, p 0.15, n 252 | r2 0.036, p 0.003, n 239 |
| Mean pairwise Jaccard similarity vs year | rises, r2 0.42, p < 0.001 | **falls**, slope -0.0034 per year, r2 0.53, p 2e-05 |
| Bray-Curtis similarity | similar pattern | falls, r2 0.38 |
| Distance-decay slope vs year | flattens | rho +0.32, p 0.11 (flatter, not clear) |
| Turnover share of Jaccard dissimilarity | turnover stronger | 0.81 |
| Q1 temperature trend | rises about 1 C | +0.014 C/yr, r2 0.13, p 0.053 (HadISST) |
| Band temperature difference vs Jaccard dissimilarity | rs -0.46 | rs 0.00 |
| Temperature-latitude gradient vs year | rs +0.60 | rs +0.13 |

The loss of similarity holds in all 12 variants I tried (two rarefaction depths, taxa present in at least 0, 5 or 10 years, 35 or 34 rectangles; slopes -0.013 to -0.033 per decade, all p < 0.04). In an exploratory check that I did not save, restricting to taxa seen in at least 15 years removed the trend (slope near 0), which would put the fall in taxa recorded in few years, possibly changing identification effort or taxonomy in DATRAS; the saved sensitivity table stops at taxa seen in at least 10 years, where the fall is still present. The turnover share is reproduced. I cannot say why the published rise is absent: candidates are the DATRAS revisions since 2014, the unknown rectangle list and the rarefaction details. I have not tested a finfish-only subset (no taxonomy was fetched).

### B. ST-MS-GDUM on the fish
Unit: rectangle-year rarefied to one random haul (35 sites, 878 units, 27 years). Predictors: sea temperature and log depth. Orders 2, 3, 4, 6; incidence and relative abundance.

- **Spatial dissimilarity rises** (table `A_spatial_trend.csv`, incidence): +0.035 per decade at q = 2 (SE 0.006, p 1e-5), +0.042, +0.047, +0.045 at q = 3, 4, 6. Matched spatial support (rectangles sampled in at least 25 years) gives +0.026 to +0.030 per decade. Relative abundance rises as well (+0.043 at q = 2, falling to +0.013 at q = 6). Three other random haul draws give the same slopes (+0.033 to +0.037 at q = 2). This agrees with my reproduction and disagrees with the paper.
- **Large opposing parts, small net.** At q = 2 annual transitions: gross homogenisation 0.22, gross differentiation 0.22, net +0.005. Ten-year contrasts: 0.23, 0.27, net +0.034; twenty-year: 0.25, 0.32, net +0.066. Net grows with the lag, so annual changes do not telescope into the long-term change on this unbalanced panel. Both loss and gain contribute to both directions (Fig. 4).
- **Orders and metrics differ.** Gross components fall with order for relative abundance (0.25 at q = 2 to 0.04 at q = 6, 10-year contrasts) and from 0.23 to 0.16 for incidence; the trend per decade is similar across incidence orders and shrinks with order for abundance (Fig. 3, Fig. 8). Whether the trend varies with latitude was not tested.
- **Environment.** Held-out skill over the geography-and-lag model is 0.07-0.26 for spatial, temporal and mixed dissimilarity (RMSE 0.09-0.12; `A_heldout_rmse.csv`). Depth carries almost all of it (importance 0.11-0.23); sea temperature adds 0.02-0.08 for spatial dissimilarity when held-out sites are the test, and is negative for temporal dissimilarity (-0.04 to -0.09) and near zero for mixed (-0.03 to +0.03) when held-out years are the test (Fig. 5). For the four components, skill is 0.10 for loss homogenisation, 0.03 for loss differentiation, -0.003 for gain homogenisation and -0.03 for gain differentiation (position-spread run, q = 2); temperature change is not an informative predictor (Fig. 6, Fig. 7). Initial position beats change in position; spread is more informative than position for dissimilarity (spread 0.17 vs position 0.06 at q = 2, spatial blocks).
- **Reconciliation.** For fish, independent component predictions never leave the endpoint bounds. For the birds they do in 0.02% of rows (largest violation 0.105); reconciled predictions never do (`*_reconciliation.csv`).

Hypotheses: H-A1 (spatial dissimilarity falls) failed; H-A2 (temperature explains spatial and mixed dissimilarity beyond geography) only weakly supported for spatial and not for temporal or mixed; H-A3 not supported; H-A4 and H-A5: incidence and abundance trends differ in size and the orders differ, as listed.

## B. British birds (Wayman et al. 2024)

### Data and original-analysis reproduction
Archive `10.5061/dryad.hx3ffbgm6` (zip MD5 e3759e90d136802c340c84d78505ba28; `GCBcode.zip` MD5 4377c1e47030783b108b975f6946faae). 2,291 hectads and 159 species columns (after merging the hooded crow into the carrion crow as in the original). Regions are the focal hectad plus its neighbours (up to 9 hectads, 30 km). Missing hectad-period observations: none (complete presence-absence for the 2,291 hectads in both periods).

Reproducing the regional four-part Whittaker-beta partition from the presence-absence files: **97.9% of regions match the archive's `data_30km.csv` exactly** when the two period files are paired by row position, as the original script does. Paired by hectad name, only 67% match. The reason: in the archive, `pa_1990_10.csv` is sorted differently from `pa_2010_10.csv` and the shapefile (648 of 2,291 hectads sit at a different row), and the original code assigns identifiers by row position. I cannot tell whether this alignment problem is in the archived files only or also in the authors' working files. It does not change the headline: mean regional change in beta is -0.118 as archived and -0.111 when aligned by name; 73% and 72% of regions homogenise; colonisation-driven homogenisation -0.306 vs -0.296, extirpation-driven differentiation +0.154 vs +0.146. ST-MS-GDUM results below use the name-aligned data, with the as-archived version as a sensitivity (`B_change_components.csv`, both given).

| Published (archive) | Reproduced as archived | Reproduced aligned by name |
|---|---|---|
| Mean change in beta -0.1180 | -0.1176 | -0.1107 |
| Colonisation-driven homogenisation -0.307 | -0.306 | -0.296 |
| Extirpation-driven homogenisation -0.109 | -0.109 | -0.094 |
| Colonisation-driven differentiation +0.144 | +0.144 | +0.134 |
| Extirpation-driven differentiation +0.154 | +0.154 | +0.146 |

### ST-MS-GDUM within regions
All q-subsets of a region's hectads, matched across the two periods; regions weighted equally. Net change in dissimilarity is negative at every order and grows more negative with order: -0.054 (q = 2), -0.077, -0.091, -0.107 (q = 6); 76-77% of regions homogenise by ST-MS-GDUM (72-73% by the original beta). Gross homogenisation (0.17 to 0.24) is larger than gross differentiation (0.12 to 0.14), and both are large.

| q | loss_hom | gain_hom | loss_dif | gain_dif |
|---|---|---|---|---|
| 2 | -0.043 | -0.128 | +0.056 | +0.062 |
| 3 | -0.050 | -0.164 | +0.065 | +0.072 |
| 4 | -0.050 | -0.179 | +0.065 | +0.073 |
| 6 | -0.047 | -0.190 | +0.061 | +0.070 |

- **H-B1 supported.** Gain contributes 75-80% of the homogenisation, as in the original (colonisation -0.306 vs extirpation -0.109).
- **H-B2 not supported.** In ST-MS-GDUM, gain contributes as much as or more than loss to differentiation (0.062 vs 0.056 at q = 2). In the original the extirpation share is only 52% (+0.154 vs +0.144), so the published claim is a small difference that the different metric does not reproduce.
- **H-B3 supported.** The 47 most generalist species (lowest specialisation quartile, 29% of species) supply 39% of gross homogenisation at q = 2 (0.067 of 0.171), nearly all from gains of shared species (-0.056); the 37 most specialised (Q4) supply 12%. Species-level parts are in `B_species_parts.csv`.
- **H-B4 not supported.** Regional climate and land-cover change give held-out region-block skill of +0.047 (loss differentiation) and +0.029 (loss homogenisation) at q = 2, but -0.035 (gain homogenisation), -0.046 (gain differentiation) and -0.005 for the total change. Land cover leads the loss components (importance 0.025-0.033); climate has zero or negative importance. Results are similar at q = 4 and 6. Regional predictors only; no position or spread.
- **Higher order.** Gross homogenisation and the net rise with q, so the extra structure is a stronger and more gain-driven homogenisation at larger group sizes, which a pairwise or whole-region beta does not show. This is descriptive.
- **Reconciliation.** Independent predictions leave the [0, 1] endpoint bound in 0.02% of rows (maximum 0.105); reconciled predictions never do, and gain-homogenisation error falls from 0.0058 to 0.0038.

## C. Boreal lake macrophytes (Lindholm et al. 2019)
Not done. Files needed: the species CSV, the environmental CSV and the readme from `10.5061/dryad.t1g1jwsxv`. This is the negative-homogenisation benchmark and the one most needed to test that the model does not invent homogenisation.

## Summary of the benchmark
| Published finding | Reproduced original | ST-MS-GDUM | Agreement | Environmental held-out gain | Added insight | Limitations |
|---|---|---|---|---|---|---|
| A. Fish homogenise (similarity rises), tied to warming | No; similarity falls (r2 0.53) | Spatial dissimilarity rises at all orders | Disagrees with the paper, agrees with the reproduction | Depth 0.07-0.26; temperature about 0 | Gross homogenisation and differentiation each about 0.22 with net +0.005; net grows with lag; abundance and incidence differ | Rectangle list unknown; DATRAS revised; temperature substituted; one haul per unit |
| B. Homogenisation by colonisation | Yes (97.9% of regions exact as archived) | Gain share of homogenisation 75-80% | Agrees | n/a | Order dependence; 39% of homogenisation from 29% of species | Row misalignment in the archive; incidence only |
| B. Differentiation by extirpation | Yes (52% vs 48%) | Gain at least as large as loss | Disagrees | n/a | none | Published difference is small |
| B. Generalists matter | n/a | Yes, 39% from the lowest specialisation quartile | Agrees | n/a | Quantified by component | Descriptive, not a regression |
| B. Climate and land change explain components | n/a | Held-out skill -0.05 to +0.05; total -0.005 | Not supported | At or below zero | None | Regional predictors only |
| C. No net change; pH and elevation matter | Not done | Not done | Not assessed | Not assessed | Not assessed | Files not obtained |

Levels of success: (1) mathematical, met for A and B; (2) ecological, not met for A, partly met for B; (3) environmental, not met for A or B; (4) added value, met for A (gross opposing parts, lag dependence) and partly for B. Fig. 10 shows this. The central question is only partly answered: the framework recovers the structure of an established gain-driven homogenisation in the birds and adds order and species detail, but it did not reproduce the fish result, it did not attribute change to the environment, and the negative benchmark is untested.

## Limits that apply to everything above
- Held-out environmental skill is small, and several negative values are kept in the figures and tables.
- Predictor-rank stability was summarised across orders and validation schemes only (depth ranked first for 50-80% of order and scheme combinations, by component); per-fold rank tables are not stored by the Phase VIII code.
- Sampling-budget sensitivity was not run beyond one budget (400 combinations; all combinations at q = 2 for dynamic accounting and within birds regions); response saturation was not assessed separately. Uncertainty for the fish trends is a year-level regression SE; site or region block resampling was not run.
- The fish latitude question and the full dynamic position-versus-spread regression on matched ΔP and ΔS were not done beyond the Phase IX grouping run (Fig. 7); the matched component regression for the fish is the Phase VIII regression with per-variable and per-block grouping.
- Whether the fish discrepancy is a data-version or reconstruction issue cannot be decided from these data.

## Corrections made
The Phase IX plain-run guide, its tables and figure s7 described the loss components with shared and unshared reversed. The correct reading is: losing an unshared species homogenises (-0.078), losing a shared species differentiates (+0.095); gaining a shared species homogenises (-0.092), gaining an unshared species differentiates (+0.077). `SIMPLE_RUN.md`, `results/simple_tables.md`, `scripts/10_simple_figures.R` and `figures/s7_*` were corrected.
