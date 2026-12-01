# Dataset 5 — European marine fish (demersal trawl surveys): documented as not estimable

## Verified record
* Receveur A, Leprieur F, Ellingsen K, ... Auber A (2024) Long-term changes in taxonomic and functional composition of European marine fish communities. *Ecography*, doi:10.1111/ecog.07234 (primary article listed on the Dryad record; the instructions gave no paper).
* Data: Dryad doi:10.5061/dryad.x69p8czsj (version of 2024-05-21): `df_env.csv`, `df_MFA.csv`, `df_PCA.csv`, `README.md`; zip sha-256 8c4b343a...bb27bd. Code: github.com/auroreRECE/European_demersal_fish_assemblages (Zenodo doi:10.5281/zenodo.11190119; not downloaded).

## Published patterns (abstract)
Spatial variation in fish species composition is more than twice the temporal variation, with a marked spatial continuum in taxonomic composition and a more homogeneous pattern in functional composition. The fastest-warming regions show increasing dominance and abundance of r-strategy species,
slower-warming regions of K-strategy species. Sea surface temperature, surface salinity and chlorophyll-a most consistently influenced spatial patterns; bottom temperature and oxygen the temporal patterns. Functional composition was more closely related to the environment than taxonomic composition. 1994–2019, 21 surveys in European seas (DATRAS and MEDITS), ICES rectangles.

## Eligibility: not estimable from the deposit
The files hold, per trawl, the coordinates on three axes of a multiple factor analysis and of a principal component analysis (`df_MFA.csv`, `df_PCA.csv`) and the environmental parameters of the ICES rectangle (year, quarter, ecoregion, survey, depth, chlorophyll-a, mixed-layer depth, oxygen, temperature, current, salinity and their standard deviations; `df_env.csv`).
**There is no species-by-trawl abundance or incidence matrix**: the README states that the catches are public in DATRAS for the North-East Atlantic, are available on request for the Mediterranean (MEDITS), that the trait table is available on request, and that the fishing data come from Global Fishing Watch. Fishing pressure is not in the deposit either.
The four-part accounting needs the species composition at each site and date, so nothing about gains, losses, homogenisation or differentiation can be estimated from these files. Reproducing the paper's taxonomic and functional analysis would also need the ordination coordinates, which are not the community.
Using the original DATRAS and MEDITS data would be a separate, large download with its own harmonisation (the authors' code does it) and MEDITS needs a data request; no substitution was made.

## Classification of the published findings
All published findings are **not estimable** with the deposited data; none is retrieved or contradicted.
