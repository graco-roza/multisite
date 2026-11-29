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
