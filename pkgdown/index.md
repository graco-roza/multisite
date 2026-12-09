# multisite

**Multisite Community Ecology**

A unified framework for quantifying, decomposing and modelling biodiversity across multiple ecological communities. Compare shared composition across orders, distinguish occupancy from relative abundance, quantify local distinctiveness, and model how dissimilarity varies with environmental position and spread.

<img class="multisite-hero" src="reference/figures/multisite-hero.svg" width="720" height="680" alt="Four ecological communities feed into four multisite analyses: diversity, decomposition, local distinctiveness and environmental modelling.">

## Install from GitHub

Run these commands in R to install the development version from the `multisite/initial-release` branch. Install `remotes` once if it is missing.

```r
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}
remotes::install_github(
  "graco-roza/multisite",
  ref = "multisite/initial-release"
)
library(multisite)
packageVersion("multisite")
```

To reproduce a specific version of the development build, replace the branch name in `ref` with the full Git commit SHA you used.

### Install from a local checkout

Install the runtime dependencies and run the source install from the repository root.

```r
install.packages(c("Rcpp", "nnls", "splines2", "ggplot2", "rlang", "withr"))
```

```sh
R CMD INSTALL .
```

Source installation needs R ≥ 4.0 and a working C/C++ toolchain. On Windows, install the Rtools version matched to R. On macOS, install the Xcode Command Line Tools. Linux requires the compiler and build tools provided by the distribution.

## Explore the methods

| Family | Ecological question |
| --- | --- |
| [Multisite diversity](articles/multisite-diversity.html) | How much composition is shared across orders, and which taxa contribute? |
| [Compositional decomposition](articles/compositional-decomposition.html) | How much dissimilarity is associated with missing taxa or with abundance variation among shared taxa? |
| [Local distinctiveness](articles/local-distinctiveness.html) | Which sites contribute most to dissimilarity and retain shared composition through higher orders? |
| [Environmental modelling](articles/environmental-modelling.html) | How do environmental spread and position relate to predicted dissimilarity? |
| [Sampling and diagnostics](articles/sampling-validation.html) | How well does the model predict dissimilarity in cross-validation? |

## A first analysis

The included [EPA lakes dataset](reference/epa_lakes.html) contains counts of 558 macroinvertebrate taxa, water chemistry and coordinates for 1,077 lakes from the 2017 National Lakes Assessment. Use it to compare shared composition and relate dissimilarity to lake chemistry.

```r
library(multisite)
data(epa_lakes)

community <- epa_lakes$community
environment <- epa_lakes$environment

plot(zeta_diversity(community, type = "abundance"))

model <- msgdum(community, log10(environment), order = 2, seed = 13)
summary(model)
plot(model)
```

Start with [the introductory tutorial](articles/multisite.html), browse the [function reference](reference/index.html), or read the [methodological publications](articles/publications.html). For software citation details use `citation("multisite")`. Source code and issues are on [GitHub](https://github.com/graco-roza/multisite).

The package implements the additive MS-GDUM and its matched spread-only comparator. Interpret attribution as predictive association at a specified order and within the evaluated environmental support. The [manuscript reproduction guide](https://github.com/graco-roza/multisite/tree/multisite/initial-release/manuscript-reproduction) points to the frozen analysis branch.
