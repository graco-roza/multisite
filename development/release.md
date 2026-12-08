# Release preparation

Release target: **v0.1.0**. Author metadata and MIT licence are in `DESCRIPTION`
and `LICENSE`. `inst/CITATION` provides the installed R citation and
`CITATION.cff` provides GitHub and archive metadata. Use the existing repository's
name and URL until any separate repository change is approved.

## Build from a checkout

Install R (at least 4.0), a C++ toolchain, Pandoc, and the dependencies:

```r
install.packages(c("Rcpp", "nnls", "splines2", "testthat", "knitr",
                   "rmarkdown", "pkgdown", "roxygen2"))
```

```sh
Rscript -e 'roxygen2::roxygenise()'
R CMD build .
R CMD check --as-cran multisite_0.1.0.tar.gz
Rscript -e 'pkgdown::build_site(preview = FALSE)'
```

Open `site/index.html` to preview the site. PDF reference manual checks require a
TeX installation. For a minimal source installation, only Rcpp, nnls and
splines2 are required in addition to the recommended R toolchain. The ordinary
test suite uses no GitHub dependencies. To repeat the optional original pairwise
comparison, install the reference implementation and run:

```r
remotes::install_github("dhercar/gdmmTMB")
```

```sh
Rscript development/test-pairwise-equivalence.R
```

## GitHub Pages

The workflow uploads a built site on pull requests and deploys on a push to
`main` or `multisite/initial-release`. Set the repository's Pages source to
**GitHub Actions**. The `github-pages` environment must allow the branch used for
the deployment. The static site previews locally without changing Pages settings.

## Archive and submit after approval

1. Confirm the name is still free in the current and archived CRAN listings and Bioconductor.
2. Run the GitHub Actions matrix and inspect the check logs on Linux, Windows and macOS. Run the CRAN incoming checks with network access and a complete TeX installation. Add the final check summary to `cran-comments.md`.
3. After approval, enable GitHub integration for the repository in Zenodo. Create the authorised Git tag and GitHub release for `v0.1.0` and verify the Zenodo release record. Archive source and licence metadata without including locally staged ecological data.
4. Record the assigned version DOI in the website and citation metadata. Retain the package and manuscript citations separately.
