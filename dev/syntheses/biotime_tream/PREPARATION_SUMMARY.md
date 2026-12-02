# Preparation summary (status: TREAM prepared; BioTIME and predictor extraction pending)

## What exists on disk and what does not
* **Present**: TREAM (`benchmark_data/dataset7_tream_bagit`), with Welti et al.'s own tmax and ppt values and upstream-catchment land cover, which are not used here (different extraction; upstream predictors are excluded).
* **Not present**: BioTIME (no copy anywhere on this computer or in earlier work: an earlier benchmark states BioTIME was not analysed), TerraClimate, ESA CCI land cover, and any extraction script for them. Nothing has been downloaded.

## TREAM (done)
* **Retained**: 47 programmes (metacommunities), 1,810 sites, 26,578 site-years, 725,362 taxon records. Removed: 2 empty rows in the site table, 2 duplicated locations named in the data descriptor, 4 sites that duplicate a site of another programme within 100 m (Spain_1, Spain_3_1, Spain_3_2, Sweden_2_2 lose one site each). No marine data in TREAM; upstream predictors and dam impact are not carried.
* **Sampling consistency**: exactly one sampling event per site-year, so no replicates to pool. Median 11 years per site (range 8 to 27 among programme medians), 65% of sites (mean over programmes) have gaps in their sampling years, and the median within-site range of sampling month is 2 months (up to 3). 24 site-years (all Italy_1) have no usable month (a month range such as `6to8` or missing); the 12-month climate window will use the sampling calendar year for them. Site identity is stable (one identifier and one coordinate pair per site; two Hungary_1 sites share coordinates, the two river banks of one location).
* **Overlap between programmes**: 44 pairs of sites of different programmes are within 1 km and share years, 29 of them between Spain_3_1 and Spain_3_2 (interleaved sites of what looks like one network); also France_1/France_3 (4), Norway_3_1/Norway_3_2 (3). Only the 100 m duplicates were removed; the Spain_3_1 and Spain_3_2 case needs a decision (merge or keep separate).
* **Projected predictor availability** (from years alone; nothing extracted): all 26,578 site-years fall inside the TerraClimate window; 25,245 (95%) inside the ESA CCI years (1992 to 2022), so 1,333 site-years have no land cover by design, mostly Germany_2_1 (47% of its site-years usable), Bulgaria_2 (0%), Germany_4 (38%), Bulgaria_3 (50%), Norway_1 (65%).
* **Eligible metacommunities (provisional, TREAM only)**: 41 of 47 programmes have at least one pair of sites sampled in two common years inside the predictor years (1,797 sites, 25,198 site-years). Not eligible: Bulgaria_2, Czech Republic_1, Germany_4, Germany_5, Norway_3_1, Switzerland_1 (one site each, or land cover years missing). No minimum number of sites was applied.

## BioTIME (pending)
Needs the data (Zenodo; the 2018 record with the 2021 query file is about 280 MB, BioTIME 2.0 about 1.4 GB) and a decision on the version. Planned steps with the same rules: keep non-marine realms (marine excluded, estuarine and freshwater kept only where the realm field says so), site = study plus original coordinates, pool within-site replicates, finest consistent taxonomic resolution per study, then remove studies that overlap TREAM (same place within 100 m and overlapping years, then review programme-level overlaps) and overlaps inside BioTIME.

## Predictor extraction (pending)
Identical rules for both datasets (`results/predictor_specification.csv`). Sources and access options are in the request in the conversation: TerraClimate point values (remote subsetting is small, whole files are large) and ESA CCI annual land cover maps (global 300 m; the files and any account or API key need a decision).

## Counts to report once BioTIME and the predictors exist
Coverage and sampling consistency for BioTIME, actual missing values per predictor, and the number of eligible metacommunities across both datasets.
