# multisite

**Multisite Community Ecology**

A unified framework for quantifying, decomposing and modelling biodiversity across multiple ecological communities. Compare shared composition across orders, distinguish occupancy from relative abundance, quantify local distinctiveness, and model how dissimilarity varies with environmental position and spread.

![Conceptual workflow showing a site-by-taxon table, a set of communities and its environmental spread and position.](man/figures/multisite-workflow.png)

## Install from GitHub

Run these commands in R to install the development version from the `multisite/initial-release` branch. Install `remotes` once if it is missing.

```r
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}
remotes::install_github("graco-roza/zetaGDUM", ref = "multisite/initial-release")
library(multisite)
packageVersion("multisite")
```

The GitHub repository is named `zetaGDUM`. The installed R package is named `multisite`. To reproduce a specific version of the development build, replace the branch name in `ref` with the full Git commit SHA you used.

### Install from a local checkout

Install the runtime dependencies and run the source install from the repository root.

```r
install.packages(c("Rcpp", "nnls", "splines2"))
```

```sh
R CMD INSTALL .
```

Source installation needs R ≥ 4.0 and a working C/C++ toolchain. On Windows, install the Rtools version matched to R. On macOS, install the Xcode Command Line Tools. Linux requires the compiler and build tools provided by the distribution.

## Explore the methods

| Family | Ecological question |
| --- | --- |
| [Multisite diversity](https://graco-roza.github.io/zetaGDUM/articles/multisite-diversity.html) | How much composition is shared across orders, and which taxa contribute? |
| [Compositional decomposition](https://graco-roza.github.io/zetaGDUM/articles/compositional-decomposition.html) | How much dissimilarity is associated with missing taxa or with abundance variation among shared taxa? |
| [Local distinctiveness](https://graco-roza.github.io/zetaGDUM/articles/local-distinctiveness.html) | Which sites contribute most to dissimilarity and retain shared composition through higher orders? |
| [Environmental modelling](https://graco-roza.github.io/zetaGDUM/articles/environmental-modelling.html) | How do environmental spread and position relate to predicted dissimilarity? |
| [Sampling and diagnostics](https://graco-roza.github.io/zetaGDUM/articles/sampling-validation.html) | Which orders and configurations have support, and how well does the model predict at held-out sites? |

## A first analysis

Rows are sites and columns are taxa. Order is the number of distinct sites in a set. At order two, the incidence curve gives mean pairwise shared richness and the abundance curve gives mean shared relative abundance.

```r
library(multisite)

community <- rbind(
  Lake_A = c(diatom = 7, green = 3, flagellate = 0),
  Lake_B = c(diatom = 4, green = 2, flagellate = 4),
  Lake_C = c(diatom = 1, green = 0, flagellate = 9),
  Lake_D = c(diatom = 5, green = 3, flagellate = 2)
)

zeta_curve(community, kmax = 4, type = "presence")
zeta_curve(community, kmax = 4, type = "abundance")

sets <- sample_sets(nrow(community), k = 3)
ugdm_component_response(community, sets)
```

Start with [the introductory tutorial](https://graco-roza.github.io/zetaGDUM/articles/multisite.html), browse the [function reference](https://graco-roza.github.io/zetaGDUM/reference/index.html), or read the [methodological publications](https://graco-roza.github.io/zetaGDUM/articles/publications.html). For software citation details use `citation("multisite")`. Source code and issues are on [GitHub](https://github.com/graco-roza/zetaGDUM).

The package implements the additive MS-GDUM and its matched spread-only comparator. Interpret attribution as predictive association at a specified order and within the evaluated environmental support. The [manuscript reproduction guide](manuscript-reproduction/README.md) points to the frozen analysis branch.
