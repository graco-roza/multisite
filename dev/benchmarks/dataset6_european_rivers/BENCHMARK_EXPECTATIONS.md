# Dataset 6 — European river invertebrates: expectations

Written from the paper's Methods and Results as read on 2026-12-01. **Disclosure:** a first fit of the package model (script 03) had already been run when this file was written, so it is
not a strictly pre-registered expectation list. Nothing below is taken from the model results.

## Verified bibliography
Cortés-Guzmán D, Bowler DE, Forio MAE, Goethals P, Karaouzas I, Moulinec A, Sinclair JS, Vannevel R, Haase P, Welti EAR. Recovering European river invertebrate communities homogenize or
differentiate depending on anthropogenic stress. *Global Change Biology* 32(1): e70716 (2026). doi:10.1111/gcb.70716 (PMC12824827). Data: doi:10.6084/m9.figshare.29820404 (v1).
Code: github.com/DanielaCortesGuzman/Differentiation-and-homogenization-of-European-communities (analysis and plotting only; no data preparation).
The DOI and repository in the instructions match this study.

## Hypotheses (paper)
1. Taxonomic and trait beta diversity increased on average (differentiation), more strongly in basins with lower stress.
2. (Discussion, untested) During recovery communities first homogenise under high stress, then differentiate once stress is low.

## Published patterns (as reported; numbers only where the paper gives them)
* Design: 48 basins (Ecrins catchments), 15 countries, 1994–2023; one sample per site and year, same season, at least 5 years; 5–32 sites per basin (median 8), 5–20 years (median 10).
* Multiple-site Bray-Curtis (betapart::beta.multi.abund), per basin and year: ecological-trait beta shows slight homogenisation (−10.9% over 30 years, 0.36% per year); taxonomic and
  biological-trait beta show no significant overall trend. Few basin slopes are significant.
* Stress gradients (beta ~ driver × year, each driver in its own model): 1–3% change in beta per SD of driver. Differentiation with higher EQR, lower temperature slope, less urban/agricultural
  cover, more forest; homogenisation with lower EQR, stronger warming, more urban cover, less forest. Initial beta is higher and declining in high-stress basins, lower and rising in low-stress basins.
* Additions and subtractions (Tatsumi et al. partition): additions of taxa differentiate at low warming/land-cover pressure and homogenise at high; subtractions the reverse. No clear pattern along EQR.
* Richness increased overall; richness trends were not related to beta trends.

## What the supplied data allow
* Figshare holds derived indices only (basin-year beta, site-year richness, environment, Ecopart). **No community matrix.** The paper's community comes from TREAM (Welti et al. 2024) plus
  Belgium, Germany and Greece by request. Of 48 basins, 34 are fully covered by the public TREAM files, 2 partially (BE01, BE02) and 12 not at all (BE03–05, CR01–02, FI01, GE01, GR01–04, LI01;
  117 of 448 sites). Those 14 basins are **not estimable** here.
* The paper does not state the taxonomic resolution or harmonisation. Family-level aggregation reproduces the published basin Bray-Curtis best (r = 0.96, mean absolute difference 0.009), genus level
  less well (r = 0.93), raw taxon ids least (r = 0.89). Family is used and flagged as inferred.
* EQR is derived from the invertebrate community, so it is excluded from the primary environmental model and only reproduced as a published association. Land cover (urb.full, crop.full,
  tree.full) varies by site and year; temp.change is a basin-level slope (constant within a basin) and can only act among basins.
* The published stress effects are **among-basin** (basin means of drivers, one value per basin) and concern the **trend** in beta. A within-basin pairwise model cannot test them; they need the
  per-basin decomposition of change plus an among-basin step.
