# Phase XI predeclared expectations and validation rules

Written before the ST-MS-GDUM fits of this phase, with one disclosed exception (see "Order of events"). The model is frozen: Phase VI joint model, Phase VII/VIII dynamic accounting, regression and held-out Shapley importance are reused unchanged.

## Order of events (disclosure)
- Dataset A was downloaded and the original analysis was reproduced first. During that reproduction I also ran one diagnostic ST-MS-GDUM pass at order 2 (to debug the pipeline) and saw the sign of the spatial trend before this file was committed. The expectations below were fixed from the publication text, not from that pass; they are listed so a reader can judge.
- Dataset B (birds) was obtained later, by hand, because Dryad blocked scripted downloads; it was reproduced and fitted after this file was written, with the rules below. Dataset C (macrophytes) has still not been obtained and is not fitted.

## Dataset A. Magurran et al. (2015), Scottish groundfish survey
Published expectations (from the paper):
1. Mean pairwise Jaccard similarity between nine 30-minute latitude bands increases over 1985-2013 (published r2 = 0.42, p < 0.001); Bray-Curtis shows the same pattern.
2. Local rarefied richness has no systematic trend (r2 = 0.005, p = 0.15, n = 252; mean 21.5 species).
3. The distance-decay slope flattens through time.
4. Turnover, not nestedness, dominates the Jaccard dissimilarity.
5. First-quarter temperature rises by about 1 C and the north-south gradient weakens; annual mean pairwise temperature difference correlates negatively with annual Jaccard dissimilarity change (rs = -0.46, p = 0.026, n = 23).

Reconstruction rules (the paper does not list the 35 rectangles in text):
- DATRAS survey SWC-IBTS (1985-2010) plus the same survey under its later code SCOWCGFS (2011-2013), quarter 1, valid hauls only (HaulVal = V), 1992 and 1995 excluded as in the paper.
- 35 rectangles = those sampled in at least 20 years (a gap separates 20 from 19 years; the rule gives exactly 35).
- CPUE = individuals per 1-h tow (TotalNo x 60 / HaulDur). Absent from a valid catch = absent; rectangle-years with no haul are unobserved, not absent.
- Original analysis reproduced at the band level with equal-effort rarefaction (K = 2 hauls per band-year, 200 draws; K = 3 as sensitivity).

ST-MS-GDUM unit: rectangle-year, rarefied to one randomly drawn haul (so effort is identical), 35 sites, orders 2, 3, 4, 6, incidence and relative abundance. Predictors: first-quarter sea temperature and log haul depth. Sampling effort is controlled by design, not entered as a predictor.

Hypotheses for ST-MS-GDUM on A, each with the result that would count as agreement:
- H-A1 Spatial dissimilarity falls over 1985-2013 (negative slope per decade, interval excluding zero) at order 2 and at higher orders.
- H-A2 Temperature explains spatial and mixed dissimilarity beyond geography (positive held-out Shapley importance with geography adjustment).
- H-A3 Temperature change explains homogenising components beyond geography.
- H-A4 Incidence and relative-abundance trends may differ; no direction is predeclared.
- H-A5 Orders may differ; no direction is predeclared.

Declared substitution: DATRAS carries no temperature for this survey (SurTemp and BotTemp are missing in every haul). Temperature is the Met Office HadISST v1.1 January-March mean (1-degree cell). It is not the original ICES oceanographic series, so reproduction of the temperature results is only approximate.

## Dataset B. Wayman et al. (2024), British birds (Dryad 10.5061/dryad.hx3ffbgm6)
Obtained by hand (the user saved the Dryad zip; MD5 e3759e90d136802c340c84d78505ba28). Expectations tested: colonisation contributes more to homogenisation and extirpation more to differentiation; generalists contribute disproportionately to homogenisation; regional climate and land-cover change explain different components; higher order adds structure. Regional change predictors stay regional change predictors (no site-level values are made up). Only two survey periods exist, so held-out regions are the validation, with no temporal-transfer claim.

## Dataset C. Lindholm et al. (2019), boreal lake macrophytes (Dryad 10.5061/dryad.t1g1jwsxv)
Not fitted (files not obtained). Expectations: no systematic homogenisation or differentiation; net spatial dissimilarity roughly stable with large opposing gains and losses; pH and elevation important for spatial dissimilarity; land use weak. A non-significant trend is not read as exact stability; effect sizes and uncertainty are reported.

## Blockers
- Dryad refuses scripted downloads (HTTP 401 on the API, 403 and a proof-of-work bot check on the web file links). I did not work around the bot check. Dataset B was saved by hand. Dataset C still needs its three files (species CSV, environment CSV, readme) saved by hand and pointed to with ST11_DIR.
- Nature's article page needs a login; the open-access copy on Europe PMC (PMC4598618) was used to read the Methods.

## Validation rules (all datasets)
- Held-out blocks: sites or regions (three spatial blocks for ST-MS-GDUM validation; geographic blocks as a second version), year blocks, and forward-in-time blocks where the series allows. No overlapping community observation is shared between training and testing combinations (the Phase VI/VIII fold construction enforces this).
- Scaling, spline knots and penalties are fitted on training data only (Phase VI/VIII behaviour).
- Primary evidence for environmental attribution is held-out predictive Shapley importance, not in-sample drop-one. Negative importance is retained.
- Environmental attribution counts as supported only if the full model beats the nuisance-only model on held-out loss.
- Success is judged at four levels: mathematical (identity and signs), ecological (agreement with the published phenomenon), environmental (held-out gain consistent with published relationships), and added value (information absent from the pairwise original). Correct sign of net change alone is not success.
- A small net change is never read as stability when gross homogenisation and differentiation are both large.

## Added before fitting dataset B
- Unit and scale: 10 km hectads inside the original 30 km regions (focal hectad plus neighbours, up to 9). Within-region combinations are all q-subsets of a region's hectads, matched in the two atlas periods (1988-91 and 2008-11). Incidence only (the archive has presence-absence).
- Reproduction target: the archive's own regional columns (`data_30km.csv`: BetaT1, BetaT2, ERHomo, ERHete, CRHete, CRHomo) are recomputed from `pa_1990_10.csv` and `pa_2010_10.csv` with a port of the original `ecopart.multi`.
- Regional change predictors (HadUK-Grid temperature and precipitation change, land-cover change) stay regional: every combination in a region carries that region's value; no hectad-level environment and no position/spread are built. The within-region standard deviations of climate change supplied in the archive are not used.
- Validation: five geographic region blocks; any training region that shares a hectad with a test region is dropped, so overlapping observations never sit on both sides. No temporal-transfer claim (two periods).
- Hypotheses: H-B1 colonisation contributes more than extirpation to homogenisation; H-B2 extirpation contributes more than colonisation to differentiation; H-B3 generalists (lowest quartile of the specialisation index) contribute disproportionately to homogenisation; H-B4 regional climate and land-cover change have held-out skill for the matching components.
