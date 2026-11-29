# Phase XII predeclared rules and expectations (Blowes et al. 2024)

Written after the data were acquired, the authors' selection was rebuilt, the empirical mandala was reproduced and the region-level zeta accounting was run (identity checks only seen), and before any comparison of zeta change with Whittaker change, any classification, any Tatsumi tabulation by mandala category, or any disagreement analysis. Model: Phase VI-VIII, unchanged.

## What the paper reports
Blowes et al. (2024), Science Advances, "Synthesis reveals approximately balanced biotic differentiation and homogenization": 525 regions (461 metacommunity time series or resurveys, 64 checklists); no change is the most common outcome, with many cases of homogenisation and differentiation; a weak average homogenising trend (about 0.3% more shared species per year) that is carried by checklist data with long durations and large extents. Local changes dominate variation.

## Data rules
- Source: the authors' GitHub repositories (analysis, `metacommunity_surveys` v2.5, `checklist_change` v1.2, `homogenisation-richness` v1.1). The Zenodo archive (10.5281/zenodo.10460999) returned HTTP 403 to scripted requests and was not used.
- Community matrices exist only for the Homogenisation database (resurveys and checklists). BioTIME, RivFishTIME, the invertebrate compilations and the richness-only studies ship only as aggregated richness (alpha and gamma) in the analysis repository and are not rebuilt. No community matrix is invented from alpha and gamma.
- Selection, endpoints and effort standardisation follow the authors' scripts (`R/select.R` is a port with paths and plots removed). Duration convention: dt = t2 - t1 + 1. Site is the unit of combination; all sites of a region that are present at both endpoints.
- The analysis population is the rebuilt regions whose gamma richness and endpoint years match a published region exactly (matched set); all rebuilt regions are a sensitivity.

## Quantities
- Whittaker: r_alpha = log(alpha1/alpha0)/dt on mean local richness (ratio of means), r_gamma = log(gamma1/gamma0)/dt, r_beta = r_gamma - r_alpha. Positive = differentiation, negative = homogenisation.
- Zeta: mean combination dissimilarity D-bar_q (primary) and the occupancy bridge D-tilde_q = 1 - zeta-bar_q / alpha; orders 2, 3, 4, 6; relative-abundance D_A where the data are abundance, density or relative abundance (not cover scales).
- Combinations: all q-subsets of sites when there are at most 1,500, else a seeded uniform sample of 1,500, compared with an independent seed.
- Annualised change: (D1 - D0)/dt.

## Hypotheses (directions fixed before the comparison)
1. The empirical mandala from the processed tables reproduces approximately balanced homogenisation (about 47%) and differentiation (about 52%); resurveys lean differentiating and checklists lean homogenising.
2. D-bar and D-tilde are close but not identical; the identities hold to machine precision (checked).
3. Zeta and Whittaker agree on direction in most regions where both change clearly, with weaker agreement in regions with small change. No claim of numerical equivalence.
4. Approximate balance holds at every order. If the balance shifts with order, that is reported as an order effect.
5. Regions classed as stable by Whittaker beta include substantial gross homogenising and differentiating contributions.
6. Checklist regions differ from resurvey regions in the direction of the mean change.
7. No environmental regression: the compilation carries no environmental predictors and none will be downloaded; coordinates enter only as geography.

## Uncertainty and near-zero classification
- Region intervals: site subsampling (leave-one-site-out jackknife for up to 12 sites; delete-d jackknife with 100 subsamples of 80% of the sites otherwise). A region is homogenising or differentiating when the 90% interval excludes zero.
- Near-zero thresholds for sensitivity: |r_beta| below 0.001, 0.0025 or 0.005 per year; |annualised D-bar change| below 0.0005, 0.001 or 0.0025 per year.
- Synthesis: the region is the analytical unit and datasets (source studies) are resampled as clusters (2,000 bootstrap draws). Combinations are never treated as replicates.

## Not done by design
Joint spatiotemporal model, position and spread, dynamic regression and Shapley importance: not run, because the compilation has no environmental predictors and only two time points per region for the rebuilt communities. This is stated as a limitation, not a failure.
