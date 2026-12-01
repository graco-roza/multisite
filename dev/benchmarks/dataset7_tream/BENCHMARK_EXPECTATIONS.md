# Dataset 7 — TREAM (European freshwater macroinvertebrate time series): expectations

Written on 2026-12-01 from the verified texts of the data descriptor and of the recovery paper, **before any TREAM model was fitted**. Only the data structure had been inspected.

## Verified bibliography
* Data descriptor: Welti EAR, Bowler DE, ... Haase P (2024) Time series of freshwater macroinvertebrate abundances and site characteristics of European streams and rivers. *Scientific Data* 11: 601. doi:10.1038/s41597-024-03445-3.
  Data: KNB doi:10.5063/F1NG4P4R (also figshare 10.6084/m9.figshare.22227841). The DOI and repository in the instructions match.
* Recovery analysis that used the data: Haase P et al. (2023) The recovery of European freshwater biodiversity has come to a halt. *Nature* 620: 582–588. doi:10.1038/s41586-023-06400-1.

## Design (descriptor)
1,816 time series (sites) in 22 countries, 1968–2020, 41 independent projects (the files list 48 `study_id`s in 42 projects); mean 14.9 sampling years (8–32); 2,648 taxa; one sample per site-year within three consecutive months.
Resolution: 762 time series mainly species, 537 genus/mixed, 517 family. **Sampling methods, effort and seasonality are standardised within a time series but not across projects, so raw data are not directly comparable across projects.**
Predictors: 12-month mean maximum temperature and cumulative precipitation before sampling (TerraClimate, annual); percent upstream urban and crop cover (ESA CCI, annual maps 1992–2018); dam impact score; stream order, flow accumulation, elevation, slope (site level); site-level trends of temperature and precipitation.
Caveats stated by the authors: two time series overlap in location (sites 100000001/100000309 and 100000002/100000308); some Danish series switch genus to species for a taxon part-way through (Baetidae, Brachycentridae, Chironomidae, Gammaridae, Oligochaeta, Simuliidae), which can look like compositional change; taxonomic backbone is freshwaterecology.info.

## Hypotheses (Haase et al. 2023)
Abundance, taxonomic and functional diversity increased, consistent with a recovery; recovery was strongest around the end of the 20th century and has slowed since about 2010.

## Published patterns (reported)
* Taxon richness +0.73% per year, abundance +1.17% per year (1968–2020); richness increased at 70% of sites, abundance at 61%; richness declined at 30% and abundance at 39%.
* Recovery slowed: richness trends started declining around 2010 and averaged zero around 2013. Taxonomic evenness −0.54% per year, temporal turnover −0.2% per year.
* Associations of site-level trends with standardised drivers (positive coefficient: sites with higher values of the driver had higher trends):
  * higher **mean temperature**: richness trends higher; more **warming** (temperature slope): negative effect on richness and abundance trends;
  * greater **increase in precipitation**: negative effect on taxon and functional richness trends; mean precipitation: negative effect on abundance trends;
  * higher **dam impact**: negative on richness and abundance trends; higher **cropland**: negative on richness and abundance; higher **urban cover**: negative on richness;
  * stream characteristics: little effect.
* Not reported by the paper: any analysis of spatial homogenisation or differentiation (beta diversity change), additions versus subtractions, or compensation among drivers.

## What this means for the benchmark
* **Directly comparable by reproduction:** richness and abundance trends and their driver associations (simple per-site slopes and standardised regressions, descriptive; the paper used hierarchical Bayesian models).
* **Not directly comparable:** the homogenisation/differentiation decomposition and the compensation analysis have no published counterpart here. They are reported as new results, not as retrieved or contradicted findings. Where a published quantity is related (temporal turnover), the relation is noted.
* **Overlap with Dataset 6:** 331 of the 1,818 sites (16 studies) are also in Dataset 6, whose community came from TREAM. They are not independent evidence. Results are reported for all sites and for the sites **not** in Dataset 6.
* **Metacommunity:** the descriptor says data are not comparable across projects, so the study (`study_id`) is the unit within which sites are combined; studies with fewer than 5 sites are left out of the primary analysis.
* Land cover varies much less through time than climate within a site, so the compensation analysis can use temperature and precipitation changes, while land cover and dams act as context.
