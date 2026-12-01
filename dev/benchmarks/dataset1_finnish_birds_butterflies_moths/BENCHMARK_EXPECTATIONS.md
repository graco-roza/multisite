# Dataset 1 — Finnish birds, butterflies and moths: expectations and eligibility

## Verified record
* Mäkinen J, Antão LH, Heliölä J, Kuussaari M, Lehikoinen A, Huikkonen I-M, Leinonen R, Roslin T, Saastamoinen M, ... The pace and drivers of community change vary over space and time. *Ecography* (doi:10.1002/ecog.07335).
* Data: Dryad doi:10.5061/dryad.905qfttsh (version 8, published 2025-05-22, CC0; `data.7z` 202.8 MB, sha-256 cbb970e7...54586, and `README.md`). Code: Zenodo doi:10.5281/zenodo.10420300 (`R.7z`, 8,115 bytes, md5 98ddbbb5f90551a8e80d43f191f45a88, downloaded and read, not run).
  The DOI in the instructions matches the intended study.

## Hypotheses and published patterns (abstract of the paper and the Dryad record)
Concept: "non-stationary community responses": the imprints of environmental filtering (climate, land cover) and of random processes on spatial and temporal dissimilarity vary over time and space.
* Spatial dissimilarity: environmental filtering had a larger imprint than random processes.
* Butterflies and moths: environmental filtering shifted from being associated mainly with land cover to mainly with climate, read as a likely regime shift with warming.
* Temporal dissimilarity of birds and butterflies: the imprints of environmental filtering and random processes varied between sites; a stationary model could not track the site-specific processes.
* The imprints did not change linearly along the 1,200-km latitudinal gradient.
* Not reported: any analysis of homogenisation versus differentiation, gains versus losses, or compensation.

## Design
Birds: 1,147 sites (1,149 transects), 1978–2020 (49 years), one visit per year in June, 145 species, counts. Butterflies: 101 agricultural-landscape transects, 1999–2020, at least seven visits per season, 92 species, counts.
Moths: 99 light-trap sites, 1993–2018, weekly traps (series with fewer than six or more than eight trap days discarded), 908 species, counts. Predictors: climate (growing-season heat sum and precipitation, freezing days and snow-cover days of the preceding winter; Aalto et al. 2016 gridded climatology) and land cover (broadleaf, coniferous and mixed forest, land-cover entropy, agriculture, grassland; CORINE 2000, 2006, 2012, 2018); bioclimatic zones.

## Eligibility for the decomposition: not estimable
The Dryad README states that the compiled files (`Community_environment_data_<group>.RData`) hold, for **pairs of samples**, the Bray-Curtis dissimilarity (`sp`), the geographical and temporal distance, the **differences** in each climate and land-cover variable, the mean abundance and the richness
difference, and the focal site, year and coordinates. They contain **no site-by-species community matrices and no values of the predictors themselves**, only differences. The four-part accounting needs the species composition of each site at each date, and the position and spread
features need the predictor values, so neither can be built from these files. The model's pairwise (static) components could be fitted to the dissimilarity tables, but that is a different analysis from this benchmark and cannot say anything about gains and losses.
The raw monitoring data are held by the Finnish Museum of Natural History (birds, laji.fi collection HR.61), the Finnish Environment Institute (moths, laji.fi HR.4511) and eBMS (butterflies), and need accounts or access requests; they are a different download from the deposited dataset, and no substitution was made.

**Caveat on the evidence:** the archive itself could not be opened. Dryad's file API answers 401 (login required) and a further automated attempt was blocked, so the description above rests on the Dryad README (9 KB) and the abstract, not on the files.

## Classification of the published findings
All three published findings are **not estimable** with these data (no community matrices or predictor values); none can be retrieved or contradicted. The deposit would support only the authors' own pairwise INLA analysis.
