# multisite

**Multisite Community Ecology**

A unified framework for quantifying, decomposing and modelling biodiversity across multiple ecological communities. Compare shared composition across orders, distinguish occupancy from relative abundance, quantify local distinctiveness, and model how dissimilarity varies with environmental position and spread.

![Four ecological communities and four multisite analyses.](man/figures/multisite-hero.svg)

## Install from GitHub

Run these commands in R. Install `remotes` once if it is missing.

```r
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}
remotes::install_github("graco-roza/multisite")
library(multisite)
packageVersion("multisite")
```

To install the exact version used in an analysis, give the full Git commit SHA in the `ref` argument.

The online tutorials are available independently of the installation. To build the vignettes locally, install the Quarto CLI (CI uses 1.9.37) and the suggested R packages, then set `build_vignettes = TRUE`. Open the installed vignettes with `browseVignettes("multisite")`.

### Install from a local checkout

Install the runtime dependencies and run the source install from the repository root.

```r
install.packages(c("Rcpp", "RANN", "ggplot2", "nnls", "patchwork", "rlang",
                   "scales", "splines2", "withr"))
```

```sh
R CMD INSTALL .
```

Source installation needs R ≥ 4.0 and a working C/C++ toolchain. On Windows, install the Rtools version matched to R. On macOS, install the Xcode Command Line Tools. Linux requires the compiler and build tools provided by the distribution.

## Explore the methods

The two-page [cheat sheet](https://graco-roza.github.io/multisite/multisite-cheatsheet.pdf) shows the main functions with their figures.

| Family | Ecological question |
| --- | --- |
| [Multisite diversity](https://graco-roza.github.io/multisite/articles/multisite-diversity.html) | How much composition is shared across orders, and which taxa contribute? |
| [Compositional decomposition](https://graco-roza.github.io/multisite/articles/compositional-decomposition.html) | How much dissimilarity is associated with missing taxa or with abundance variation among shared taxa? |
| [Local distinctiveness](https://graco-roza.github.io/multisite/articles/local-distinctiveness.html) | Which sites contribute most to dissimilarity and retain shared composition through higher orders? |
| [Environmental modelling](https://graco-roza.github.io/multisite/articles/environmental-modelling.html) | How do environmental spread and position relate to predicted dissimilarity? |
| [Sampling and diagnostics](https://graco-roza.github.io/multisite/articles/sampling-validation.html) | How well does the model predict dissimilarity in cross-validation? |

## A first analysis

The included [Barro Colorado Island dataset](https://graco-roza.github.io/multisite/reference/bci_1985.html) contains counts of 307 tree species across 1,250 quadrats from the 1985 census. Use it to compare shared composition and follow the retention of two focal quadrats.

```r
library(multisite)
data(bci_1985)

community <- bci_1985$community
plot(zeta_diversity(community, type = "abundance"))

retention <- local_retention(community, type = "incidence", max_order = 100)
plot(retention, sites = bci_1985$focal_sites)
```

Plan the site combinations, then model the recommended zeta orders in one call.

```r
data(epa_lakes)
nutrients <- log10(epa_lakes$environment[c("TP", "TN", "Chla")])

plan <- zeta_order_information(epa_lakes$community, nutrients, seed = 1)
models <- msgdum(epa_lakes$community, nutrients, sampling = plan, seed = 1)
plot(models)
plot(msgdum_variance_partition(models))
```

The [local distinctiveness vignette](https://graco-roza.github.io/multisite/articles/local-distinctiveness.html) compares full-order retention and maps local contributions. The [EPA lakes dataset](https://graco-roza.github.io/multisite/reference/epa_lakes.html) provides water chemistry for the environmental modelling examples.

Start with [the introductory tutorial](https://graco-roza.github.io/multisite/articles/multisite.html), browse the [function reference](https://graco-roza.github.io/multisite/reference/index.html), or read the [methodological publications](https://graco-roza.github.io/multisite/articles/publications.html). For software citation details use `citation("multisite")`. Source code and issues are on [GitHub](https://github.com/graco-roza/multisite).

The package implements the additive MS-GDUM and its matched spread-only comparator. Interpret attribution as predictive association at a specified order and within the evaluated environmental support.
