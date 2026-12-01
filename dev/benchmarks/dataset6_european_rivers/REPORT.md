# Dataset 6 (European river invertebrates): first benchmark result

Cortés-Guzmán et al. 2026, *Global Change Biology* 32(1): e70716. 34 of the 48 basins have community data in the public TREAM files; the other 14 (117 of 448 sites) are not estimable here.
One model for Europe: combinations of sites are formed only within each original basin, and every basin, pair of dates and combination is weighted equally. Community: family-level incidence
(the resolution that best reproduces the published basin Bray-Curtis; inferred). Predictors: urban, cropland and forest cover (site-year) and the basin temperature slope; EQR is excluded because it is derived
partly from the community. Unpenalised, in sample, no cross-validation, no tests. Scripts 01 to 05 and `results/` reproduce everything; the raw data are kept outside the repository.

**What the decomposition shows.** Across Europe the net change in taxonomic dissimilarity is close to zero (annual -0.0015, five-year -0.013, ten-year -0.037) while the gross change is large (0.38 annual,
0.47 ten-year): homogenising and differentiating changes are almost equal (H = 0.19, F = 0.19 per annual step), so 99.6% of the annual gross change cancels (92% over ten years). Net homogenisation grows with the interval.
This matches the paper's "no significant overall taxonomic trend" and shows how much reorganisation a net trend hides.

**Agreement with the published stress gradients** (net change per year across basins, Spearman rho, descriptive): EQR +0.47 to +0.63 (retrieved), urban cover -0.32 to -0.51 (retrieved), temperature slope -0.23 to -0.27
(right direction, weak), forest cover and cropland in the **opposite** direction to the paper (-0.09 to -0.19 and +0.12 to +0.19; contradicted, with strong collinearity between them). The per-basin net change tracks the published
per-basin beta trend only partly (rho 0.17 to 0.43; same sign in 62% to 68% of basins).

**Response to environmental context** (support rule: values inside the observed range and inside the joint environment by a Mahalanobis check). Interquartile contrasts of the fitted net change, annual: urban cover -0.0063 (more urban,
more homogenising: retrieved), forest cover -0.0159 and cropland +0.0157 (both opposite to the paper, and the two are collinear), basin temperature slope +0.0106 (higher warming goes with more differentiation, opposite to the paper and to the
simple basin correlation of -0.24: the model holds baseline dissimilarity, richness, geography and land cover fixed, so the sign is not stable across the two views). Changes in land cover and temperature slope have no supported curves (they do not vary within a basin).

**What the model cannot do with these predictors.** The environment adds little beyond the baseline (D2_env 0.02 to 0.10 annual, 0.04 to 0.21 over five and ten years). Fitted environmental contributions are negligible
(G_env about 0.0008 against a gross change of 0.38): the basin temperature slope is constant within a basin and so can only act as context, and land cover changes by about 0.001 to 0.002 per site. The compensation hypothesis
through environmental *change* is therefore not estimable in this dataset. The published stress effects are among-basin contrasts of context; the model describes within-basin change, so it can say what is happening (large cancellation)
and how the fitted response depends on context, but not why through the change in these predictors.

See `results/benchmark_agreement.csv` for each published finding with its classification.
