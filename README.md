# zetaGDUM

**What drives differences in community composition across space and through time?**

zetaGDUM fits spatiotemporal dissimilarity models to monitoring data. You give it three tables you already have (the community, the environmental predictors, and the
location of the sites) and it tells you which predictors explain compositional differences between sites and between years, how strongly, and with what uncertainty.
It builds on zeta diversity (the composition shared by any number of communities), so the same questions can be asked of two communities or of many at once.

```r
# install.packages("remotes"); remotes::install_github("graco-roza/zetaGDUM")
library(zetaGDUM)
```

## Quick start

```r
data(st_example)          # 40 lakes x 12 years x 90 species (simulated)
lapply(st_example, dim)   # community, predictors, space

cb  <- st_combinations(st_example$community, st_example$predictors, space = st_example$space,
                       time = "year", q = 2)          # 1. draw combinations of communities
lam <- st_tune_lambda(~ ., cb)                        # 2. (optional) choose a penalty for this dataset
m   <- st_model(~ ., cb, lambda = lam)                # 3. fit
m                                                     #    R2 by comparison type

boot <- st_bootstrap(m, 100)                          # 4. uncertainty (Bayesian bootstrap over sites)
st_plot(m, boot = boot)                               # 5. effects: spread, position and space
```

### The three tables

| Table | One row per | Columns |
|---|---|---|
| `community` | site and date | `site`, `time`, then one column per species (presence/absence or abundances; values above 0 count as present) |
| `predictors` | site and date | `site`, `time`, then one column per environmental variable |
| `space` | site | longitude and latitude (`lon`, `lat`), projected coordinates, a distance matrix, or spatial eigenvectors (dbMEM, AEM, ...). Say which with `space.type`; the default is `"lonlat"` |

Predictors and community rows are matched by site and date, so they do not have to be in the same order. If your time column is not called `time`, use `time = "year"`.

### How to read the results

For any combination of communities the model asks how different they are, and what explains it.

* **Spread** is how far apart the communities are along a gradient. A steep curve means that sites or years that differ in that variable also differ in composition.
* **Position** is where the communities sit along the gradient, regardless of how far apart they are. It captures, for example, that communities in the warm end of the range
  differ from those in the cold end in a way that is not just distance.
* **Space and time** are the baseline: communities further apart in space or in time differ more even without an environmental effect, through dispersal limitation and drift.
  Predictor effects are what remains **after** this baseline, so they are conservative for variables that are themselves spatially or temporally structured.
* **R2** is reported separately for pairs of communities from different sites at the same date (*spatial*), the same site at different dates (*temporal*), and different sites at different dates (*mixed*).

### Choosing what to explain

By default the model explains how different communities are in composition (`response = "total"`, Sorensen-type). The same responses as in the multi-site GDUM are available, including abundance:

```r
st_combinations(comm, pred, space, response = "turnover")      # replacement only
st_combinations(comm, pred, space, response = "relative")      # relative abundance (effort drops out)
st_combinations(comm, pred, space, response = "bray_curtis")   # raw counts: needs comparable sampling effort
```

`"total"`, `"turnover"` and `"nestedness"` use presence/absence; `"relative"`, `"bray_curtis"`, `"balanced"` and `"gradient"` use abundances.

### Choosing what goes in the model

```r
st_model(~ ., cb)                                          # all predictors, position and spread
st_model(~ temperature + spread(nutrients), cb)            # nutrients: spread only
st_model(~ . + space(dbmem, k = 5), cb)                    # use your own spatial eigenvectors instead of distance
st_cv_blocks(m); st_cv_years(m); st_cv_predictor(m)        # validation, when you want it
```

Spatial eigenvectors (dbMEM, AEM, Moran maps) are computed by you with the package of your choice and passed in as a table; zetaGDUM treats them as spatial
structure, never as coordinates or predictors. The vignette shows how.

## Homogenisation and differentiation through time

Compare the **same** sites at two dates and ask whether they became more alike (homogenisation) or more different (differentiation), what drove it, and whether it cancels out.
The change in dissimilarity is split exactly into four parts: species **lost** or **gained**, in ways that **homogenise** or **differentiate**.

```r
tr <- st_transitions(st_example$community, st_example$predictors, st_example$space, time = "year", interval = 5)
st_decompose(tr)$metacommunity           # net change N, gross change A, and the share that cancels (C)

m  <- st_change_model(~ ., tr)           # which predictors explain each part (unpenalised, in sample)
st_response(m)                           # fitted response along each gradient, in original units
ct <- st_contributions(m)                # exact contribution of each predictor's observed change
ct$compensation                          # within-predictor and between-predictor cancellation

st_null(tr, "permute_dates")            # observed change against what random date order gives (also "stationary": the sampling-noise floor)
plot(st_decompose(tr))                   # net, gross homogenising and gross differentiating change through time
plot(m)                                  # in-sample deviance explained: baseline versus baseline + environment
plot(st_response(m))                     # response curves for each predictor and each quantity
plot(ct)                                 # signed contributions and how much cancels within and between predictors
```

* `interval` can be `"adjacent"` (the original survey intervals, nothing interpolated), a number of years (`1`, `5`, `10`), or `"longest"`.
* A site that was not sampled at a date must be left out of the table, not recorded as zeros.
* With several regions or basins, pass `metacommunity = "basin"` (a column of the community table, or a vector named by site): combinations are formed only within a metacommunity, its own survey dates are used, and one model weights every metacommunity, every pair of dates and every combination equally. Results are reported per metacommunity and overall.
* A predictor that does not change through time (land use measured once, say) explains context but not change, and is handled automatically.
* Contributions are fitted associations along observed changes, not causal effects.

## Zeta diversity and multi-site dissimilarity models

The package also computes zeta diversity for presence-absence and abundance data at any order, with exact species weights, the retention-rate breakpoint, turnover and
nestedness components for sets of sites, and multi-site generalised dissimilarity uniqueness models (GDUM) with paired Bayesian-bootstrap importance.

```r
sim <- simulate_metacommunity(100, 100, seed = 1)
cur <- zeta_curve(sim$comm); zeta_break(cur)               # zeta curve, retention rate and breakpoint
zeta_weights(sim$comm, k = 5)                              # which species an order represents
res <- zeta_orders(sim$comm, sim$env, sim$coords, M = 5000, ndraw = 50,
                   groups = list(env1 = "env1", env2 = "env2", distance = "distance"))
compare_orders(res, "importance")
```

## Main functions

| Function | Purpose |
|---|---|
| `st_combinations()` | draw combinations of communities from your three tables |
| `st_model()`, `st_tune_lambda()` | fit the spatiotemporal model; choose its penalty for a dataset |
| `st_bootstrap()`, `st_effects()`, `st_plot()` | uncertainty and the spread, position and space effects |
| `st_cv()`, `st_cv_blocks()`, `st_cv_years()`, `st_cv_predictor()`, `st_split_*()` | cross-validation by site blocks, years, or leaving a predictor out |
| `st_transitions()`, `st_decompose()` | compare the same sites at two dates; the four-part accounting of homogenisation and differentiation |
| `st_change_model()`, `st_response()`, `st_contributions()` | environmental model of the four parts, response curves, exact predictor contributions and compensation |
| `zeta_curve()`, `zeta_break()`, `zeta_weights()` | zeta curve, retention rate and breakpoint, species weights |
| `zeta_sets()`, `pair_partition()`, `species_contributions()` | components of dissimilarity for sets of sites |
| `ugdm_design()`, `ugdm_fit()`, `ugdm_importance()`, `ugdm_shapley()` | multi-site GDUM and its importance |
| `zeta_orders()`, `compare_orders()` | the multi-site GDUM across orders with paired bootstrap |
| `simulate_metacommunity()`, `st_example` | simulation and an example dataset |

## Things to keep in mind

* Raw-count abundance responses (`"bray_curtis"`, `"balanced"`, `"gradient"`) depend on total abundance, so they need comparable sampling effort among communities; `"relative"` does not.
* The change workflow (`st_transitions()` onwards) uses sets of `q` sites compared at two dates; response curves are for pairs of sites (`q = 2`). Predictors must be numeric.
* Predictor effects are net of the space and time baseline; a variable that changes steadily with time will partly be absorbed by the time term.
* A penalty (`lambda`) is not applied by default. When there are many or highly correlated predictors, or few sites, tune one with `st_tune_lambda()`.
* For sets of more than two communities the shared-composition partition uses species shared by every community; it does not capture all replacement among subsets.

Background on the multi-site models and their validation is in `dev/validation/`.
