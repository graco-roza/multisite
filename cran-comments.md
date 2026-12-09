## Submission

This is the first submission of multisite (version 0.1.0).

## Test environments

<!-- Fill in after the final runs. Keep only the environments that actually ran. -->

* local: macOS (arm64), R 4.6.1
* GitHub Actions: ubuntu-latest (R release, R devel)
* GitHub Actions: windows-latest (R release)
* GitHub Actions: macos-latest (R release)
* win-builder: R devel, R release
* macOS builder (mac.r-project.org): R release

## R CMD check results

<!-- Replace with the final counts from the runs above. -->

0 errors | 0 warnings | 1 note (new submission)

* This is a new submission.

  The new-submission NOTE may also list words in DESCRIPTION as possibly
  misspelled. Likely candidates are "multisite", "zeta" and "generalised"
  (British spelling). These are correct technical terms.

* The incoming checks may note that the title begins with the package name.
  This is intended: "multisite" is the established ecological term for
  analyses that span many sites at once (as in multisite dissimilarity and
  multisite community ecology), so "Multisite Community Ecology" names the
  field the package serves rather than repeating the package name.

## Notes for the CRAN team

* The package contains C++ code compiled through Rcpp. It does not set
  `CXX_STD` or request a specific C++ standard.
* The vignettes are written in Quarto (`VignetteBuilder: quarto`) and need
  the Quarto command-line tool to rebuild.

## Downstream dependencies

There are currently no downstream dependencies.
