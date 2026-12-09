# EPA lakes example data

`epa_lakes.R` packages the processed 2017 National Lakes Assessment workbooks used for the manuscript. Run it from the package root with the two processed workbooks, `LUSBM_2.xlsx` and `LUSZP_2.xlsx`, as arguments. The second workbook supplies only the eligibility check for the shared comparison pool. The original workbooks are not distributed with the package. An optional third argument names a folder for the public NLA 2017 tables that supply the extra `epa_lakes$environment` predictors and `epa_lakes$ecoregion` (water chemistry, site information, Secchi and landscape metrics); the script downloads any that are missing from the EPA URLs listed in `nla_files` and checks that the public water chemistry reproduces the packaged `TP`, `TN` and `Chla` values.

The archived preparation scripts are `docs/fig6_eutrophication/01_prep.R` at [`d76c69b`](https://github.com/graco-roza/multisite/blob/d76c69b4d2db48357960a7029e7dac13c65caf62/docs/fig6_eutrophication/01_prep.R) and `docs/final_empirical_analysis/00_data.R` at [`181b48b`](https://github.com/graco-roza/multisite/blob/181b48bbd85d5bf8630c9d5d449b116f0acfec67/docs/final_empirical_analysis/00_data.R). The package script retains their filters and site order for the primary macroinvertebrate pool. It preserves the original measurements and labels and saves three aligned R tables and the ecoregion factor. See `?epa_lakes` for the source archive, licence and measurement units.

# BCI 1985 example data

Run `Rscript data-raw/bci_1985.R /path/to/paper_mee/bci/out/bci_matrices.rds`
from the package root. The script packages the existing manuscript matrix.
The census is [Condit et al. (2019)](https://doi.org/10.15146/5xcp-0d46),
available under CC0 1.0. The regular grid centres are derived from the manuscript
quadrat identifiers and checked against the archived grid origins. Q1 and Q2
follow `paper_mee/final/figure4_local_redesign.R`.

The separately sourced [ForestGEO habitat layer](https://forestgeo.github.io/bciex/reference/bci_habitat.html)
is available from its original distributor under separate terms.
