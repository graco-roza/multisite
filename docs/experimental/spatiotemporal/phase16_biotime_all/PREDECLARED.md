# Phase XVI — BioTIME as it comes: all usable studies, heterogeneous structure, for a later meta-analysis

Written before any model was fitted. Model architecture and Phase VI–VIII code unchanged. This phase supersedes the Phase XV selection (which required 8 cells with 15 years and rarefied every study); Phase XV stays as a documented subset result.

## Aim
Collect a wide range of datasets, not a standardised design, and let the joint model report for each study how much of the compositional change is explained by the environment within the spatial, temporal and mixed classes. Studies differ in how many sites repeat across years, how many sites there are, extent, duration and effort; those differences are the explanatory variables for a later meta-analysis. Nothing here is pooled into a single claim.

## Data and units
- BioTIME v2 (2025 release; local copy, not committed). Records from 2001 onwards (the range covered by the land-cover product), species resolution, with coordinates.
- Site = 0.25 x 0.25 degree cell (the grid of the environmental rasters). A cell-year community is the presence/absence of all species recorded in that cell and year, pooling all samples. **No rarefaction.** Sites need not repeat across years; the model uses whichever pair classes the data provide.
- Cap: at most 300 cells per study (the cells with the most years, ties broken by seed 16), only to keep runtime bounded; recorded per study.
- Eligibility (structure only, not outcome): at least 3 years, at least 4 cells, at least 30 cell-years and at least 10 species after the cap. Every eligible study is attempted; failures are reported with the reason.

## Study descriptors recorded for the meta-analysis
Years, first and last year, duration, cells, cell-years, cells per year (median, maximum), share of cells observed in at least two years, share of cell-years in repeated cells, spatial extent (maximum distance between cells, km), species, realm, taxon, mean and CV of samples per cell-year, correlation of cell-year richness with sampling effort, mean richness.

## Environment
Annual mean temperature, annual precipitation (ERA5-Land monthly aggregates) and woody and human-dominated land-cover fractions (MODIS MCD12Q1, 500 m pixels averaged to 0.25 degrees), 2001–2023, exported once as global rasters from Google Earth Engine and extracted at cell centres. A variable is used in a study only if its standard deviation across that study's cell-years exceeds 0.01. Marine cells use the same ERA5-Land air temperature where it is defined; cells with no value are dropped, and the share dropped is reported per study.

## Model
`st8_joint`, q = 2 and 4, held-out year blocks, balanced weighting, geography in the nuisance set, pair budget 300 (sensitivity 1500). For each study and class the output is held-out skill of the environment over the nuisance model and the importance of each predictor. A class that cannot be estimated for a study (too few pairs) is reported as not estimable, not as zero.

## Reporting
- Per study table of skill by class and order plus all descriptors (the meta-analysis input).
- Descriptive summaries only: distribution of skill by class, by realm and taxon, and as a function of descriptors (plots). No confirmatory test and no single pooled claim in this phase.
- Sensitivity: second seed for the cell cap, pair budget 1500, and a rarefied copy for studies where effort correlates with richness (|r| > 0.3).
- Failures and exclusions listed with reasons.
