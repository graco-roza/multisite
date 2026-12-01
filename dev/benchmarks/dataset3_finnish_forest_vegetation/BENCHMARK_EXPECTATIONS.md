# Dataset 3 — Finnish forest understorey vegetation: expectations

Written on 2026-12-01 from the verified text of the paper and the Dryad metadata, **before any model was fitted** (only file headers, counts per category and a check of a few site pairs had been looked at).

## Verified record
* Kaarlejärvi E, Hautier Y, Reinikainen M, ... Olofsson J (2021) Temporal biodiversity change following disturbance varies along an environmental gradient. *Global Ecology and Biogeography*, doi:10.1111/geb.13233 (the DOI in the instructions matches; the instructions gave no author list).
* Data: Dryad doi:10.5061/dryad.44j0zpcck (version of 2021-10-04): `subsetA.csv`, `subsetB.csv`, `Metadata_subsets_A_B.docx`; zip sha-256 45085c0b...407e5560.

## Design (paper and metadata)
Systematic network of 1,700 forest sites of the 8th Finnish National Forest Inventory, established in 1985–1986 (clusters 16 km apart in the south, 24 and 32 km in the north), resurveyed in 1995; a subset of 443 sites (at most one per cluster) was resurveyed in 2006.
Understorey vascular plants: species cover on four permanent 2 m2 plots per site (averaged). Soil fertility: organic-layer C:N measured in 2006 (low C:N = fertile). Temperature: growing degree days above 5 °C over the ten years before each survey. Disturbance: type (nine categories grouped into regeneration cuttings, commercial thinning and
pre-commercial tending) and time since the latest major disturbance (1, 2–5, 6–10 years; stand-age classes older than that). **Subset A:** sites without management between two surveys (1985–1995 or 1995–2006) with known time since disturbance (533 site-period pairs, 477 sites; 199 pairs have C:N). **Subset B:** 142 sites managed between 1985 and 1995, by disturbance type.
There are no site coordinates in the files, only cluster, bioclimatic zone (five, south to north) and site identifiers.

## Published patterns
* The impact of disturbance on temporal turnover depends on soil fertility: the greatest turnover occurred in the most fertile forests immediately after disturbance, where gains and losses of species strongly altered the dominance structure.
* Undisturbed old forests and nutrient-poor habitats had stable dominant species even when most species changed identity.
* In undisturbed decades (n = 169 sites) richness was almost static and not affected by time since disturbance or fertility, despite high turnover. Fertile sites (low C:N) had higher abundance-based turnover, a higher share of species changing identity, and more gains and more losses than poor sites.
  The fertility effect on abundance-based turnover and on losses depended on time since disturbance: in recently disturbed sites (1–20 years) turnover and losses were highest in fertile sites; in stands older than about 100 years they were low and unrelated to fertility; in the oldest forests (over 140 years) all metrics were low and unrelated to fertility.
* Identity shifts translated to dominance changes only in sites disturbed less than about 60 years ago and in the most fertile habitats.
* Not reported: spatial homogenisation or differentiation among sites, or compensation among drivers.

## What this means for the benchmark
* **Reproducible directly:** the within-site temporal turnover patterns (richness-based turnover, gains, losses, richness change by time since disturbance and along the C:N gradient) from the 1985–1995 and 1995–2006 pairs.
* **Not directly comparable:** the decomposition of the change in **spatial** dissimilarity among sites (the paper has no spatial analysis). It is reported as a new result, with the gross reorganisation in recently disturbed fertile forests as the nearest analogue of "greatest turnover".
* **Metacommunity:** the sites are a national inventory network without coordinates in the files; the original treatments are kept as the units: undisturbed forests (subset A), and the managed sites of subset B by disturbance type. Fertility and age classes split subset A for the descriptive decomposition only. The 142 managed sites have a single date pair, so they get a descriptive decomposition, not a regression.
* Disturbance type is categorical, which the model does not take: treatments are handled by stratification, not by indicator contrasts. Time since disturbance is a pair-level variable and enters as site-level context.
