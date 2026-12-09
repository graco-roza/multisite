# Initial CRAN submission preparation

`multisite` 0.1.0 consolidates the additive ecological workflows from
zetaGDUM. The package uses compiled code and includes six vignettes built around one
redistributable teaching dataset. Runtime dependencies are listed under
`Imports` in `DESCRIPTION`.

The optional cross-package comparison against gdmmTMB lives in the development
repository. The distributed package and its ordinary tests use CRAN dependencies.

Before submission, add the results from current CRAN incoming checks and the
Linux, Windows and macOS jobs. Check name availability again and attach the
final contact and release metadata.

Local `R CMD check` on macOS arm64 with R 4.6.1 completed with
0 errors, 0 warnings and 0 notes. The CRAN incoming title heuristic flags
the requested title “Multisite Community Ecology” because it begins with the
package name. All documented examples, vignettes and the PDF manual ran.
