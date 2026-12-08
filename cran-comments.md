# Initial CRAN submission preparation

`multisite` 0.1.0 consolidates the additive ecological workflows from
zetaGDUM. The package has three non-base runtime dependencies (Rcpp, nnls,
splines2), uses compiled code and includes six small synthetic-data vignettes.

The optional cross-package comparison against gdmmTMB lives in the development
repository. The distributed package and its ordinary tests use CRAN dependencies.

Before submission, add the results from current CRAN incoming checks and the
Linux, Windows and macOS jobs. Check name availability again and attach the
final contact and release metadata.

Local `R CMD check` on macOS arm64 with R 4.6.1 completed with
0 errors, 0 warnings and 0 notes. The CRAN incoming title heuristic flags
the requested title “Multisite Community Ecology” because it begins with the
package name. All documented examples, vignettes and the PDF manual ran.
