# Manuscript reproduction

The frozen empirical workflows, figure tables, analysis settings and audit live on the [final empirical analysis branch at 181b48b](https://github.com/graco-roza/multisite/tree/181b48b/docs/final_empirical_analysis). Start with the [final handover](https://github.com/graco-roza/multisite/blob/181b48b/docs/final_empirical_analysis/FINAL_HANDOVER.md) for the current scripts, data requirements, seeds and links to analysis outputs. It supersedes earlier figure instructions in that archive.

To reconstruct the original software environment, check out `1ddbdb875cff0be6d1743857cca20927e874de65` in a separate worktree, install it with `R CMD INSTALL -l <library> <worktree>`, and point the analysis scripts to that library using `ZG_LIB6`. The archived scripts use the original `zetaGDUM` package name. Set the study data and local paths described in the handover before running them.

The manuscript analyses use the 1985 Barro Colorado Island tree census and 2017 lake macroinvertebrate and zooplankton communities. The package tutorials use a separately bundled dataset from Amazonian headwater streams. The archived workflows require the original ecological inputs and include steps specific to the authors’ file layout.

For a comparison with the current API, install the frozen package and current
package into separate libraries and run from the repository root:

```sh
Rscript development/check-frozen-results.R /path/to/frozen-library /path/to/current-library
```

This checks the two installed packages against the same fixed regression input
using their respective function names. The archived manuscript scripts remain
paired with the original package and commit above.
