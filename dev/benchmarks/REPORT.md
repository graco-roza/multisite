# Benchmarking the spatiotemporal models against published studies

Seven datasets were planned. Five could be analysed (2, 3, 4, 6, 7) and two could not (1 and 5: the deposits hold pairwise tables or environment and ordination coordinates, not community matrices). Every dataset has its expectations file (written before any model was fitted), its scripts, its compact results and an agreement table; `cross_dataset_summary.csv` and `figures/fig5_cross_dataset_synthesis.*` summarise them. All fits are unpenalised and in sample; there is no cross-validation, bootstrap or significance test.
The raw data are kept outside the repository (checksums in the manifests).

| Dataset | Source | Metacommunity (unit) | Estimable |
|---|---|---|---|
| 1 Finnish birds, butterflies, moths | Mäkinen et al., Ecography | – | no: pairwise Bray-Curtis tables and covariate differences only |
| 2 Finnish lake macrophytes | Lindholm et al. 2020, 2021 | 27 lakes, five decades | yes |
| 3 Finnish forest understorey | Kaarlejärvi et al. 2021 | treatments (undisturbed; managed by type), fertility by age groups | yes |
| 4 Estuarine fish | Troast et al. 2020 | 29 lagoon groups (whole lagoon; three regions) | yes (effort rarefied) |
| 5 Marine fish | Receveur et al. 2024 | – | no: no catches in the deposit |
| 6 River invertebrates | Cortés-Guzmán et al. 2026 | 34 of 48 basins | yes (community from TREAM; 14 basins lack it) |
| 7 TREAM | Welti et al. 2024; Haase et al. 2023 | 25 studies (overlap with 6 reported separately) | yes |

## Which published patterns are retrieved
Of 59 findings, 21 are retrieved, 10 partially retrieved, 9 contradicted, 14 not directly comparable (the paper analysed something the accounting does not, or nothing comparable) and 5 not estimable. What is retrieved is mostly the descriptive layer: the gamma and beta diversity levels and the richness-difference share of the lake macrophytes (exactly), the pH and elevation drivers (macrophytes),
the turnover patterns along time since disturbance and fertility (forests), the environmental trends and the south-versus-north separation (fish), the share of sites gaining richness and abundance (TREAM: 70% and 60%), and the stress gradients that run through urban cover and ecological quality (river invertebrates).

## Where it disagrees with previous findings
* River invertebrates: forest and cropland cover and, in the model-based contrasts, the temperature slope, act in the direction opposite to the paper; forest and cropland are strongly collinear.
* Estuarine fish: the northward shift of the biogeographic break is not reproduced (my own two-cluster split is not the authors' method) and temperature and dissolved oxygen do not emerge as the main descriptors (geographic distance does).
* TREAM: the associations of the trend in richness with warming, cropland and urban cover have the opposite sign in a simple least-squares fit without study or country effects.
Several of these are differences of method, not clean contradictions, and they are flagged as such in the agreement tables.

## What the accounting adds that net analyses overlook
1. **A net change near zero hides a large, almost entirely cancelling reorganisation.** The net change in spatial dissimilarity is close to zero in every dataset while the gross change is large: 99.6% of the annual gross change cancels in the river basins, 99.7% in TREAM, 99% in the fish and in the forests, 96% in the lake macrophytes (91% to 94% over ten years in rivers and TREAM).
   A conventional net analysis would call this stability.
2. **Stability can hide phases and directions.** The lake macrophytes show net homogenisation from the 1940s to the 1970s (gains making lakes alike) and net differentiation from the 2000s to the 2010s (losses of shared species), cancelling over the 70 years, in line with the papers' gain and loss story. In the forests, regeneration cutting differentiates and lighter management homogenises, and fertile soils reorganise most soon after disturbance. In the fish, small and large seines move in opposite directions over longer intervals.
3. **Environmental compensation is detectable where predictors change within sites and explain something.** In the lake macrophytes the change in pH pushes towards differentiation while agriculture and ditches push towards homogenisation, and 73% of the gross environmental contribution cancels (20% of the observed gross change); in the forests warming and stand ageing oppose each other (82% to 97% cancels; 17% to 27% of the gross change).
   In TREAM the fitted contributions are small (negligible by the 5% rule) but cancel between predictors (urban versus temperature and cropland over five years). In the river basins the predictors carry context, not within-basin change, and in the fish the contributions are 1% to 6% of the gross change and the apparent compensation with conductivity is the offsetting of two near-identical predictors (r = 0.977). So the central hypothesis is supported in two datasets, weakly in one, and not estimable or artefactual in the others.

## What to keep in mind
* The environmental contributions are fitted associations along observed changes, not causes, and they usually explain a small share of the observed change (deviance beyond the baseline 0.02 to 0.46).
* Combinations of sites share sites, so the many combinations are not independent observations; the small datasets (27 lakes, 28 to 85 forest sites per treatment) rest on few sites.
* Choices that matter and are documented per dataset: the metacommunity (basin, study, treatment, lagoon), the taxonomic resolution (family for the rivers), effort standardisation (rarefaction of the fish events; the fixed elevation of the 2010s lake rows), collinear predictors (salinity and conductivity), and the support rule of the response curves (a Mahalanobis check on the joint environment).
* The rivers and TREAM overlap on 331 sites; the TREAM results are shown with and without them and the independent subset gives the same picture.
* The pairwise Sørensen change in the decomposition and the multiple-site beta used by some papers are different quantities and are not expected to match; where a published level is reproduced exactly (the macrophyte beta and gamma), the same metric was used.
