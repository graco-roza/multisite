# zetaGDUM

*What drives compositional change among sites, and how?*

[![status: in development](https://img.shields.io/badge/status-in%20development-orange)](#status)

The package compares **sets of sites**, not only pairs. For community data (counts, biomass or
presence--absence) and site predictors it separates

* **how different the sites are along a gradient** (*spread*, drawn as a GDM-style partial ecological
  distance curve), from
* **where on the gradient they are** (*position*, drawn as a forest plot), for
* **two kinds of compositional change**: taxa gained, lost or replaced (*occupancy-associated*) and
  the same taxa changing in abundance (*heterogeneity*),

with uncertainty from a Bayesian bootstrap over sites, a fair allocation of explained deviance
among predictors (Shapley and Owen values), and the coordinates of your sites treated as predictors too,
so a latitudinal gradient is not mistaken for distance decay.

<img src="man/figures/overview.png" alt="Spread curves (left) and position effects (right) for two predictors" width="100%">

*Simulated example: spread (left) and position (right) effects of two predictors.*

## A first analysis

```r
# remotes::install_github("graco-roza/zetaGDUM")
library(zetaGDUM)

sim  <- simulate_metacommunity(n_sites = 70, n_species = 70, seed = 3)   # replace by your data
sets <- sample_sets(70, k = 3, M = 1500, seed = 1)          # sets of three sites
y    <- ugdm_component_response(sim$comm, sets)             # total, occupancy, heterogeneity
design <- ugdm_component_design(sim$env, sets, coordinates = sim$coords)

fit <- ugdm_fit_components(design, y, bootstrap = 100, seed = 1)  # uncertainty from the sites
summary(fit)        # deviance explained, one row of effects per predictor
plot(fit)           # spread and position side by side
```

## Where to go next

| If you want to ... | Read |
|---|---|
| understand the question, the model and how to read the figures | `vignette("components")` |
| choose how to sample site sets (and what each sampler is for) | `vignette("sampling")` |
| compute zeta diversity, retention and species contributions | the sections below |

## What is in the package

* **Zeta diversity and species contributions**: exact zeta curves for incidence and relative abundance,
  the retention rate and its breakpoint, and the exact contribution of each taxon to shared composition.
* **Local distinctiveness and retention**: how persistent the composition of one site is across the region.
* **Component models** (the core): total dissimilarity split into occupancy and heterogeneity, modelled
  with spread, position and geographic terms (`ugdm_fit_components()`).
* **Inference and attribution**: Bayesian bootstrap over sites, Shapley and Owen allocation of explained
  deviance (`ugdm_component_importance()`), spatial validation.
* **Sampling of site sets**: random, species-sharing, balanced and weighted designs.
* **A simulator** of metacommunities with environmental niches.

## Status

In development and not yet released; the interface may still change. A manuscript describing the framework
is in preparation.

## Zeta diversity tools and reference

For sets of more than two sites, the partition uses species shared by every site; it does not
capture all replacement among subsets. The simulator includes environmental niches, optional
geographic range windows and site-level thinning, but no dispersal dynamics or competition.

```r
# install.packages("remotes"); remotes::install_github("graco-roza/zetaGDUM")
library(zetaGDUM)

sim <- simulate_metacommunity(100, 100, seed = 1)

# 1. zeta curve, retention rate and breakpoint (presence, abundance, dominance)
cur <- zeta_curve(sim$comm); zeta_break(cur)
zeta_curve(sim$comm, type = "abundance")
zeta_curve(sim$comm, type = "dominance", p = 0.8)

# 2. species weights at order k (who is represented)
zeta_weights(sim$comm, k = 5)
zeta_weights(sim$comm, k = 5, abundance = TRUE)

# 3. components for sets of sites
idx <- sample_sets(100, 4, M = 2000, seed = 1)
head(zeta_sets(sim$comm, idx))
head(pair_partition(sim$comm))          # Baselga and Podani-Legendre partitions for pairs

# Species contributions sum exactly to total set dissimilarity.
inc <- species_contributions(sim$comm, idx, "presence")
rel <- species_contributions(sim$comm, idx, "relative")
head(inc$response)
head(rel$response)

# Raw-count and relative-abundance responses address different questions.
head(ugdm_response(sim$comm, idx, "bray_curtis")$y)
head(ugdm_response(sim$comm, idx, "relative")$y)

# 4. multi-site GDUM across orders, paired bootstrap, Shapley groups
res <- zeta_orders(sim$comm, sim$env, sim$coords, M = 5000, ndraw = 50,
                   groups = list(env1 = "env1", env2 = "env2", distance = "distance"))
compare_orders(res, "importance")
compare_orders(res, "shapley")
```

Main functions

| Function | Purpose |
|---|---|
| `zeta_curve()`, `zeta_break()` | exact zeta curve, retention rate, 97% breakpoint |
| `zeta_weights()` | exact share of each species at order `k` (presence or abundance) |
| `species_contributions()` | exact species contributions to total incidence, relative-abundance or raw-count dissimilarity |
| `dominance_matrix()` | locally dominant species (cumulative abundance share `p`) |
| `sample_sets()`, `zeta_sets()` | sets of sites and their turnover, total, nestedness (and abundance) components |
| `pair_partition()` | Baselga and Podani-Legendre partitions for pairs |
| `ugdm_design()`, `ugdm_fit()` | multi-site GDUM (spread = directional, position = non-directional, optional distance) |
| `ugdm_importance()`, `ugdm_shapley()` | variance-partition importance and Shapley contributions to D2 |
| `ugdm_position_design()`, `ugdm_fit_position()`, `ugdm_position_diagnostics()` | additive MS-GDUM with linear or nonlinear environmental position (spread-only comparator under identical bases, links, constraints and penalties) |
| `ugdm_component_response()`, `ugdm_component_design()`, `ugdm_fit_components()`, `ugdm_predict_components()` | coherent and independent modelling of total dissimilarity and its occupancy-associated and abundance-heterogeneity components (`spread_only` or `additive`) |
| `ugdm_within_order_importance()`, `ugdm_component_importance()` | within-order Shapley/Owen predictor attribution |
| `summary()`, `ugdm_component_effects()`, `ugdm_plot_components()` | effect sizes of a component fit: GDM-style spread curves and a position forest plot, with Bayesian-bootstrap intervals (`ugdm_fit_components(bootstrap = B)`) |
| `zeta_order_information()`, `ugdm_order_limits()` | order-selection and retention diagnostics |

The package presents an additive framework: environmental spread (I-spline) terms, optional environmental position terms and optional geographic distance. Explicit spread-by-position interaction models were evaluated and are not part of this interface (identifiability and recovery are documented in the analysis repository; the experimental implementation is kept on the `experimental/interactions` branch).
| `site_weights()`, `zeta_orders()`, `compare_orders()` | paired Bayesian bootstrap across orders |
| `simulate_metacommunity()` | niche-based simulation of a metacommunity |

Relative-abundance zeta requires non-empty sites. Raw-count abundance responses also depend on
total abundance and therefore require comparable sampling effort across sites. The GDUM fits
nonlinear set responses; similarity weights do not partition its fitted coefficients.

### Spread and position effects of a component model

```r
sets <- sample_sets(100, k = 3, M = 1000, seed = 1)
y <- ugdm_component_response(sim$comm, sets)
# coordinates add geographic distance and, by default, easting/northing predictors
design <- ugdm_component_design(sim$env, sets, coordinates = sim$coords)

# weights go to the sites (Dirichlet), a set gets the product of its sites' weights
fit <- ugdm_fit_components(design, y, bootstrap = 100, seed = 1)
summary(fit)                      # deviance explained and one row of effects per predictor
plot(fit)                         # spread (GDM-style curves) and position (forest), side by side
ugdm_plot_components(fit, which = "spread")
ugdm_plot_components(fit, which = "position", predictors = "env1")
```

See `vignette("components")` for the full workflow.

### Species-informed site-set sampling

Set `sampling = "species"` in `zeta_orders()` or `ugdm_validate()` to draw
more sets with shared species. The default mixture uses the targeted branch
half the time. Sampling weights correct the fit and summaries back to the
conventional target, including zero-sharing sets. The default
`sampling = "conventional"` retains conventional sampling. For unit working
weights on incidence or relative-abundance dissimilarity, set
`working_weights = "constant"`.

```r
fit <- zeta_orders(sim$comm, sim$env, orders = c(2, 4, 8), M = 2000,
                   sampling = "species", alpha = 0.5, working_weights = "constant")
fit$point_diagnostics
expected_species_contributions(sim$comm, k = 4, type = "relative")
```

See the [methods specification](docs/METHODS_SPEC.md) and
[validation report](docs/VALIDATION_REPORT.md).
