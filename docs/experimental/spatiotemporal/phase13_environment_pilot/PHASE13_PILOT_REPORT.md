# Phase XIII pilot: annual climate and the joint model on multi-year resurveys

A first, small version, as requested: one predictor family, one model, no expansion. Rules: [PREDECLARED.md](PREDECLARED.md). Model: Phase VI-VIII, unchanged. Scripts `scripts/01`-`04`; figure `figures/pilot_skill_importance`.

## What was run
- **27 regions from 17 datasets** (15 terrestrial, 6 freshwater, 6 marine), taken from the 44 multi-year resurvey regions with real site coordinates after three practical filters: a stable set of at least 4 sites present in most years, at least 10 sampled years, at least 10 species. 17 regions were dropped (`pilot_regions_dropped.csv`; most had 2 to 7 species, or no stable site set). Median 15 years (terrestrial), 36.5 (freshwater), 22 (marine); 1963-2021.
- **Predictors:** annual mean air temperature and annual precipitation at the region centroid (Open-Meteo, ERA5-based) for land and freshwater regions; annual mean sea-surface temperature (HadISST, 1 degree) for marine regions. One value per region and year, so spatial spread is zero and the temporal and mixed classes carry position and spread across years. No land use or human-pressure layers.
- **Model:** the joint fractional-logistic ridge (spatial, temporal, mixed combinations), geography and lag as nuisance, held-out year blocks (3), orders 2 and 4, grouped predictive Shapley importance. Incidence only. Region-level results are combined with a study-level cluster bootstrap.

## Result: no general climate effect, a few regions that respond
- **Held-out skill over the geography-and-lag model** (q = 2, mean over regions with study-level 95% interval): spatial +0.003 (-0.017 to +0.016), mixed +0.0005 (-0.017 to +0.021), **temporal -0.041 (-0.061 to -0.010)**. At q = 4: -0.020, -0.019 and -0.018, all with intervals that include zero. So adding climate does not improve held-out prediction on average, and for temporal dissimilarity at order 2 it makes it slightly worse.
- **Share of regions with positive skill** (q = 2): spatial 41%, mixed 33%, temporal 15%.
- **Importance:** mean temperature importance is near zero in all classes (temporal -0.023, interval -0.040 to +0.003); mean precipitation importance is negative for temporal dissimilarity (-0.023, -0.033 to -0.009). Neither predictor stands out.
- **Regions where a predictor is informative** (positive importance and positive skill), q = 2: temperature in 4 of 27 regions for temporal, 6 for mixed and 9 for spatial dissimilarity; precipitation in 1 of 21 (temporal), 6 (mixed) and 7 (spatial).
- **Strongest cases** (q = 2, temporal and mixed classes): the Upper San Francisco Estuary macro-zooplankton series (skill about 0.19 to 0.21, temperature; the micro and meso series are separate regions of the same study and were pooled by dataset in the intervals), the Wild Bill Kendrick Panel and Reese Tank plant regions (0.07 to 0.14), and the English moths (0.03). `informative_regions_q2.csv`.
- **By realm** (q = 2, geography in nuisance): terrestrial temporal -0.046 (15 regions), freshwater temporal -0.042 (6), marine temporal -0.028 (6); freshwater mixed and spatial are slightly positive (+0.016 and +0.017, 6 regions) with no interval support.

## What this does and does not say
- The pilot does not support a general effect of annual temperature or precipitation on gain, loss or turnover patterns across these studies. It also does not rule one out: 27 regions from 17 studies, annual means at one point per region, and a model that must learn a smooth response from 10 to 50 years per region.
- The negative temporal skill is probably overfitting (a few years per training block) rather than a real harm. I did not test that.
- Year-to-year air temperature at a point is a weak proxy for what drives aquatic or marine communities; HadISST is 1 degree.
- Held-out blocks use whole years, but combinations within a block still share sites and years, so effective sample size is smaller than the counts imply.

## Not done (candidates for later)
Land cover and human-pressure layers; seasonal and lagged climate; order 6; dynamic component regression; abundance; position and spread reported separately; a second-stage meta-regression on extent, duration and taxon; the 17 dropped regions with fewer species or no stable sites.

## Addendum: land cover (MODIS MCD12Q1)
Rules written before fetching are in the addendum of [PREDECLARED.md](PREDECLARED.md). Scripts `05`-`07`.
- **Data:** annual IGBP land cover (500 m) from 2001 onwards in a 5 km window around each region centroid, as the share of woody cover and of human-modified cover (cropland, urban, cropland mosaic). 21 land and freshwater regions had at least 8 years since 2001; marine regions are excluded.
- **Most regions barely change in land cover.** Woody share varies across years (SD above 0.01) in 9 regions and human-modified share in 6; in 8 regions neither varies, so they contribute only climate. MODIS land cover is annual, 500 m and noisy, so some of this variation is classification noise, not land-use change.
- **The comparison uses the 14 regions (8 datasets) where at least one land-cover variable varies, with identical site-years, once with climate only and once with climate plus land cover.**

| q | Class | Mean skill, climate | Mean skill, climate + land | Mean gain (study-level 95% interval) | Regions with a gain |
|---|---|---|---|---|---|
| 2 | spatial | +0.015 | -0.008 | -0.022 (-0.037 to +0.011) | 21% |
| 2 | temporal | -0.017 | -0.018 | -0.001 (-0.062 to +0.022) | 50% |
| 2 | mixed | +0.014 | +0.007 | -0.006 (-0.038 to +0.010) | 36% |
| 4 | spatial | +0.026 | -0.013 | -0.039 (-0.072 to +0.031) | 43% |
| 4 | temporal | +0.028 | -0.081 | -0.110 (-0.166 to +0.004) | 36% |
| 4 | mixed | -0.002 | -0.047 | -0.045 (-0.074 to +0.011) | 36% |

- **No consistent added value.** On average land cover lowers held-out skill slightly (temporal order 4: -0.11, interval barely including zero). Mean importance of the woody and human-modified shares is near zero with wide intervals (for example, woody in the temporal class at order 2: -0.015, interval -0.14 to +0.03).
- **Some regions do gain:** at order 2, the Moore 2022 plant regions (Wild Bill Dispersed Quadrats +0.096, Kendrick Panel +0.074, Black Springs +0.071, Rogers Lake +0.044 in the temporal class; Rogers Lake and Reese Tank in the mixed class) and the Cottonwood Lake invertebrates (mixed, +0.043). Five of these regions belong to the same study (Moore 2022), so they are not independent evidence. Restricting to regions of at most 5 km extent (8 regions) leaves the mean gain near zero (-0.03 to +0.014).
- **Reading:** with a changing predictor that is mostly constant or noisy, and 10 to 20 years per region, the model cannot attribute dynamics to land cover. This is a limit of the pilot's data, not a statement about land-use effects.
- **Candidates:** a land-cover source with real change (for example annual forest-loss layers or the 1992-2022 ESA CCI series), per-site rather than centroid values for large-extent regions, and land cover as a region-level change predictor across the whole synthesis instead of within regions.
