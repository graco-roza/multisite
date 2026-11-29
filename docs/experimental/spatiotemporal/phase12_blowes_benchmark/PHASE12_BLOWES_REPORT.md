# Phase XII. Independent validation against Blowes et al. (2024)

Branch `experimental/spatiotemporal-gdum`, after commit c686643. Model: Phase VI-VIII, unchanged. Rules: [PREDECLARED.md](PREDECLARED.md). Methods: [PHASE12_METHODS.md](PHASE12_METHODS.md). Figures `fig1`-`fig6` (PDF and PNG).

## Scope in one paragraph
Of the 525 regions, community matrices can be rebuilt only for the Homogenisation resurveys and checklists (259 regions rebuilt; **236 match published regions exactly** on endpoint years and regional richness). BioTIME, RivFishTIME, the invertebrate compilations and the richness-only studies ship only as aggregated richness, so zeta cannot be computed for them and no matrix was invented. The Zenodo archive returned HTTP 403 to scripted requests, so the same code and data were taken from the authors' GitHub repositories (release tags noted in `data_manifest/`). The compilation has no environmental predictors, so there is no environmental regression, no joint spatiotemporal fit, no position/spread and no Shapley importance in this phase.

## 1. Can we reproduce the original results?
**Yes for the empirical mandala; no for the Bayesian layer.**
- From the authors' processed tables (all 525 regions; observed local and regional changes, duration t2 - t1 + 1): **271 regions differentiate (51.6%), 247 homogenise (47.0%), 7 have no change in beta**. Approximately balanced, as published. Resurveys lean differentiating (247 vs 207), checklists lean homogenising (40 vs 24). Mean change in beta is +0.0007 per year (SE 0.0007) overall, +0.0010 for the 461 resurveys and -0.0011 (SE 0.0012) for the 64 checklists, the same pattern as the paper's weak homogenising signal that comes from checklists. Fig. 1.
- Their hierarchical brms fits are not archived. A random-intercept normal approximation gives overall means of +0.0035/yr (local) and +0.0041/yr (regional), both with 90% intervals above zero (`overall_means_approx.csv`); these are not the authors' numbers.
- Community-level rebuild with the authors' selection code: 259 regions (194 resurvey, 65 checklist) against 337 published Homogenisation regions; 235 published regions are found exactly (gamma at both endpoints and both years). For those, regional richness change matches the published jackknife values to 1e-17 (median) and mean local change agrees within 0.004. The 102 published regions not rebuilt are mostly fish resurveys (57) and invertebrate checklists; the released community tables do not reproduce them, and manual visual-inspection edits in the authors' workflow cannot be replicated.

## 2. Does normalized zeta recover approximately balanced homogenisation and differentiation?
Yes. Among the 236 matched regions, the share homogenising by point estimate is 49% (Whittaker beta) and 50% (pairwise zeta); by 90% interval it is 21% and 16% homogenising, 17% and 16% differentiating, and 61% and 68% with no clear change. Mean annualised change is +0.0013/yr for Whittaker beta (95% study-cluster interval -0.0005 to +0.0031) and +0.0008/yr for pairwise zeta (-0.0001 to +0.0018). Both intervals include zero: no net trend. Checklists homogenise by zeta (-0.00086/yr, interval -0.0022 to -0.0002; 63% of regions) and resurveys differentiate slightly (+0.00127/yr, 0.0002 to 0.0024), the same split as the paper. By Whittaker, 63% of checklist regions homogenise.

## 3. Does this depend on zeta order?
The balance does not. Share homogenising by point estimate: 50% (q = 2), 50% (3), 48% (4), 48% (6). What changes is detectability and size: regions with no clear change rise from 68% (q = 2) to 76% (q = 6), and the mean gross change per year falls by about half (gross homogenisation 0.0128 to 0.0063 per year). Agreement with Whittaker falls with order (below). Higher orders need at least q sites: q = 6 is supported in 224 of 259 regions (35 have fewer than six sites). Zero sharing (Z = 0 for a combination) is 14% of combinations at q = 2 and 45% at q = 6, and five or six regions have zero sharing in every combination at q = 4 and 6 (all at both endpoints), so their dissimilarity is saturated at 1.

## 4. Mathematical relationships (verified)
- Mean raw zeta over all combinations equals sum_s C(k_s, q)/C(n, q): maximum difference 2.3e-13 over 524 region-order checks on regions small enough to enumerate. Whittaker beta equals 1/mean(k_s/n): 1.4e-13.
- The four Tatsumi parts add to the change in D for every combination: maximum error 5.9e-15. Signs hold for every combination (loss and gain homogenisation <= 0; loss and gain differentiation >= 0).
- D-tilde (1 - zeta-bar/alpha) and the mean of combination dissimilarities D-bar are close but not equal: mean absolute difference 0.016 (q = 2), 0.009, 0.005, 0.003 (q = 6); maximum 0.12 at q = 2. Their annual changes correlate at 0.98 to 0.999.
- Sampling: when a region has more than 1,500 combinations, a seeded uniform sample of 1,500 was used. Against an independent seed, the median absolute difference in the change in D is 0.002 and the maximum 0.037 across 477 sampled incidence region-orders (`identity_checks.csv`).

## 5. Agreement between zeta and Whittaker (matched regions, `agreement_by_order.csv`)
| q | Spearman, r_beta vs change in D-bar | Direction agrees (all regions) | Direction agrees where both clear | Both clear |
|---|---|---|---|---|
| 2 | 0.64 | 77% | 95% | 60 |
| 3 | 0.55 | 75% | 92% | 49 |
| 4 | 0.50 | 71% | 88% | 43 |
| 6 | 0.45 | 68% | 79% | 24 |

(At q = 2, of 236 regions, 29 are clear homogenisation in both, 28 clear differentiation in both, and only 3 are clear in opposite directions.) Spearman correlation with the occupancy bridge D-tilde is 0.72 at q = 2 and 0.46 at q = 6. The two measures agree on direction where both detect change and disagree mostly on whether change is detectable: 31 regions are clear for Whittaker and not for zeta, 16 the other way (`classification_contingency.csv`). Near-zero classification is sensitive to the threshold: with |r_beta| < 0.001, 0.0025 or 0.005 per year, 25%, 37% or 51% of regions count as near zero (`near_zero_sensitivity.csv`).

## 6. Which gain-loss processes dominate within each mandala category?
Matched regions, q = 2, mean contributions per region to the change in D (`tatsumi_by_mandala_category.csv`, Fig. 4):
| Category (original typology) | Regions | Loss hom. | Gain hom. | Loss dif. | Gain dif. | Net |
|---|---|---|---|---|---|---|
| Gain high occupancy (homog.) | 73 | -0.045 | **-0.145** | 0.054 | 0.093 | -0.043 |
| High occupancy replace low (homog.) | 17 | -0.073 | **-0.151** | 0.079 | 0.072 | -0.073 |
| Lose low occupancy (homog.) | 14 | **-0.195** | -0.105 | 0.161 | 0.072 | -0.066 |
| Gain low occupancy (differ.) | 44 | -0.059 | -0.099 | 0.074 | **0.122** | +0.038 |
| Lose high occupancy (differ.) | 39 | -0.215 | -0.111 | **0.252** | 0.123 | +0.050 |
| Low occupancy replace high (differ.) | 21 | -0.139 | -0.100 | **0.188** | 0.150 | +0.099 |
The dominant part matches each category's name: gains of widely shared species drive "gain high occupancy" homogenisation; losses of widely shared species drive "lose high occupancy" differentiation; gains of rare species drive "gain low occupancy" differentiation. Regions classed as homogenising by Whittaker beta get 71% of their gross homogenisation from gains; regions classed as differentiating get 60% of their gross differentiation from losses.

## 7. Does apparent stability hide reorganisation?
Yes, strongly. The 145 regions whose Whittaker beta shows no clear change (q = 2) have median gross homogenisation 0.215 and gross differentiation 0.212, against a median absolute net change of 0.031. 89% have both above 0.05. At q = 6 the medians are 0.085 and 0.071, and 52% of stable regions still have both above 0.05 (`stable_regions_hidden_change.csv`). A small net is not stability.

## 8. What explains Whittaker-zeta disagreements?
Few regions disagree on direction when both are clear (3 of 236 at q = 2; none between order 2 and order 6 when both are clear). Disagreement is mainly detectability and sampling support, not opposite ecology:
- Whittaker differentiation with zeta homogenisation (1 region, 106 sites) and Whittaker homogenisation with zeta differentiation (2 regions, up to 1,100 sites): both intervals clear. Fig. 5 shows right-skewed occupancy in the large regions (most species occupy under a quarter of the sites). I did not test a mechanism, so these remain unexplained cases (`case_studies.csv`).
- 68 regions are Whittaker-stable yet show |annualised change in D| > 0.002 at q = 2. Half of these 68 have fewer than ten sites, where intervals are wide, so estimation uncertainty is a plausible part of the story; I did not separate it from ecology further.
Cases were chosen by a fixed rule (median, largest and one seeded draw per type), including agreement cases; the figure shows all of them.

## 9. Does relative abundance alter the conclusions?
No qualitatively. For the 334 abundance regions with processed Hill indices, the original shares homogenising are 45.5% (richness), 50.6% (exp Shannon) and 47.6% (Simpson effective number). Native relative-abundance zeta on the 102 matched abundance regions: 43% homogenise at q = 2 (incidence 46%), 45% at q = 3, 43% at q = 4, 45% at q = 6. Direction agreement with incidence rises from 67% (q = 2) to 85% (q = 6), Spearman 0.57 to 0.71. Mean annualised change is positive (+0.0017/yr at q = 2) for abundance as for incidence. Abundance changes are numerical as well as occurrence changes; zeta order is not Hill order.

## 10. Environmental regression
Not run: the compilation has no environmental predictors and none were downloaded, as instructed. This is an absence of data, not a failed validation.

## 11. What ST-MS-GDUM adds
- A decomposition of every region's change into four named processes (Fig. 4), which shows the original typology is a sign pattern of these processes.
- Evidence that Whittaker-stable regions carry large opposing contributions.
- An order dimension: the balance is stable, but sharing among more sites is detected less often and saturates in many species-poor regions.
- Occupancy-based mathematics (zeta from occupancy counts) that links the framework to the original quantities.

## Limits
- 236 of 525 regions have community matrices; BioTIME, fish, other invertebrates and richness-only studies are not covered, and only two endpoints per region were used (no time-series models).
- The checklist endpoints and the 'historical' communities are constructed by the authors; zeta inherits those choices.
- Intervals come from site subsampling and treat sites as exchangeable; very large regions (up to 1,297 sites) have narrow intervals. One region has a degenerate jackknife interval of zero width.
- Annualised zeta change is not comparable in magnitude with log Whittaker change. No claim of numerical equivalence is made.
- A published-region match used the key (gamma at both endpoints, both years); one rebuilt key matches two regions.
