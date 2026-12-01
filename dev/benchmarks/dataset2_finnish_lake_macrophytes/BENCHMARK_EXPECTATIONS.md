# Dataset 2 — Finnish lake macrophytes: expectations

Written on 2026-12-01 from the verified texts of the two papers, **before any model was fitted** (only the file headers and the README had been read).

## Verified record
* Lindholm M, Alahuhta J, Heino J, Toivonen H (2020) No biotic homogenisation across decades but consistent effects of landscape position and pH on macrophyte communities in boreal lakes. *Ecography* 43: 294–305. doi:10.1111/ecog.04757.
* Lindholm M, Alahuhta J, Heino J, Toivonen H (2021) Temporal beta diversity of lake plants is determined by concomitant changes in environmental factors across decades. *Journal of Ecology* 109: 819–832. doi:10.1111/1365-2745.13508
  (the instructions named the DOI but not this title; it matches).
* Data: Dryad doi:10.5061/dryad.t1g1jwsxv (version of 2021-02-02): `Lindholm_et_al_2019_Ecography_Macrophytes_1940_2010.csv`, `..._Environmental_variables_1940_2010.csv`, readme. Zip sha-256 40ce45fb...fe90cf.

## Design
27 small boreal lakes in the Kokemäenjoki drainage basin near Tampere (southern Finland; elevation 77–131 m), the same lakes in every decade, presence/absence of 67 vascular macrophyte species in the 1940s, 1970s, 1990s, 2000s and 2010s (decade labels only; no years are given).
Environment per lake and decade: pH, Secchi depth, agricultural and built area (%), amount of ditches; per lake: coordinates (ETRS-TM35FIN), elevation, maximum depth, area. No interpolation: only the five observed decades are used; the original survey intervals are 30, 20, 10 and 10 years (decades coded 1940, 1970, 1990, 2000, 2010).
There is one metacommunity (the 27 lakes).

## Published patterns (Ecography 2020)
* Gamma diversity stable: 61 species in the 1940s, 63 in the 2010s.
* Multiple-site taxon beta diversity did not change between decades (average 0.57 to 0.63); richness difference dominated over replacement (65.7–68.5% versus 31.5–34.3%) in every decade.
* **No spatial homogenisation and no differentiation** over 70 years (taxonomic, phylogenetic or functional).
* Elevation and pH were the most important variables for beta diversity in every decade: elevation first and pH second in the 1940s, pH clearly first and elevation second afterwards. GDM deviance explained 56.4% (1940s), 76.4, 73.5, 79.5 and 69.5% (2010s).
* Land use was not important, except ditches in the 1940s and built area in the 2010s; geographical distance was a weak predictor.
## Published patterns (Journal of Ecology 2021)
* Temporal change in plant communities was modest across decades; hydrophytes changed more than helophytes.
* The main change was from the 1940s to the 1970s, when gains of new species dominated everywhere in the landscape; afterwards change was modest, but from the 2000s to the 2010s losses dominated.
* Temporal changes in environmental conditions explained the temporal beta diversity.

## What this means for the benchmark
* **Comparable by reproduction:** gamma and multiple-site beta by decade; the gain/loss dominance of the temporal change between decades (per-lake counts); the ranking of pH and elevation as spatial drivers (here by the spread of the fitted partial curves, not by a permutation test).
* **Comparable with the decomposition:** the absence of systematic homogenisation or differentiation (net change near zero at each interval and overall), and whether gains dominate the early change and losses the late change.
* **Not comparable:** phylogenetic and functional facets (no trait or phylogeny data are used); GDM p-values.
* Only one metacommunity and four transitions: 27 lakes give 351 pairs per transition, so the model is fitted with a reduced predictor set and its diagnostics read carefully; no hierarchical meta-analysis is possible.
