# Dataset 4 — Indian River Lagoon estuarine fish: expectations

Written on 2026-12-01 from the verified text of the paper and the Dryad metadata, **before any model was fitted** (only counts, effort and file structure had been looked at).

## Verified record
* Troast B, Paperno R, Cook GS (2020) Multidecadal shifts in fish community diversity across a dynamic biogeographic transition zone. *Diversity and Distributions* 26: 93–107, doi:10.1111/ddi.13000 (the instructions named only the DOI; it matches).
* Data: Dryad doi:10.5061/dryad.t4b8gthxc (version of 2019-11-15): `Fish_Community_Data.csv` (146,507 species-by-event rows) and `Fish_Community_Metadata.csv`; zip sha-256 0dd7fca6...0f. Original data: Florida Fish and Wildlife Conservation Commission Fisheries-Independent Monitoring programme.

## Design
Monthly stratified-random seine sampling in the Indian River Lagoon (Florida), 27.65–28.81 °N (about 130 km), 1997–2017. Small seines (bag seines, gears 20 and 22) and large haul seines (gear 160) are analysed separately. The study area is divided into 29 bins of about 4.5 km ("groups", numbered from the south); the three basins
were pooled because their assemblages were similar. Broad regions: South (groups 1–10), Central (11–19), North (20–29). Per group and year the mean monthly abundance was 4th-root transformed. 271 taxa and 7.6 million individuals in the paper; the file has 257 taxa and 12,843 events. Environment recorded at each event: temperature, salinity, dissolved oxygen, pH, conductivity.
**Sampling effort varies a lot** (1 to 47 events per group-year; median 9 for small seines and 7 for large seines), and some group-years are unsampled (584 of 609 for small, 520 of 609 for large seines).

## Published patterns
* A biogeographic transition zone near 28 °N: the southern assemblage differs from the central and northern ones (ANOSIM R = 0.71).
* The break shifted north over 1999–2011 (years less affected by disturbance): about 21.1 km (1.63 km per year) with small seines and 8.5 km (0.65 km per year) with large seines.
* Environment over the 21 years: temperature +0.92 °C, salinity +9.35 ppt, dissolved oxygen −0.14 mg/L.
* Richness, Shannon and Simpson diversity are generally highest in the south; large seines have higher richness and lower evenness than small seines.
* Beta diversity is dominated by turnover (balance) rather than nestedness (gradient), implying species sorting along the physical environment.
* Temperature and dissolved oxygen best describe patterns of diversity and composition (excluding the sum of all variables).
* Not reported: homogenisation or differentiation of the assemblages, gains versus losses, or compensation among drivers.

## What this means for the benchmark
* **Reproducible directly:** the environmental trends; the south versus central/north separation; the location and northward shift of the best break by year (my own ANOSIM-based two-cluster split along the latitude, not the authors' chronological clustering); the turnover share of spatial beta; the ranking of temperature and dissolved oxygen as drivers (by the spread of the fitted partial curves).
* **Not directly comparable:** the decomposition of the change in spatial dissimilarity among groups, which the paper does not analyse, is reported as a new result.
* **Effort standardisation:** because incidence depends on the number of samples, each group-year is rarefied to a fixed number of events (5 for small seines, 3 for large), chosen randomly with a fixed seed; group-years with fewer events are treated as not sampled, never as empty. The paper's measure (4th-root mean monthly abundance) is used as a relative-abundance sensitivity.
* **Spatial units:** the original groups are the sites; the whole lagoon is one metacommunity, and the three broad regions are used as metacommunities in a second analysis.
