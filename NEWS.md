# multisite 0.1.0

* Lets adaptive MS-GDUM sampling reach the full combination population by default. Coverage audits process batches, and site-level Bayesian bootstrap refits can run in parallel at the fitted combination budget.

* Places the public EPA chemistry, physical, land-cover and climate variables and ecoregion in `epa_lakes$environment`, aligned with the original 1,077 sites.

* Uses repeated adaptive budgets and independent audits for MS-GDUM fits and cross-validation. Adds fold-level prediction diagnostics and redesigned sampling and observed-versus-predicted figures.

* Adds the complete 1985 Barro Colorado Island quadrat dataset for the local distinctiveness vignette.

* Adds exact local marginal loss with occurrence- and abundance-associated components, along with conditional retention plots.

* Checks compositional closure at set and summary level, adds component trajectories, and uses a common component palette.

* Adds first-order rescaling and the established `zetadiv` richness normalisations to `zeta_diversity()`. Retains the exact raw defaults and distinguishes enumerated from sampled normalised orders.

* Bundles `epa_lakes`, the manuscript’s primary EPA National Lakes Assessment 2017 macroinvertebrate data, and uses it throughout the handbook.

* Standardises the environmental model functions under `msgdum_` and the diversity, decomposition and sampling tools under their corresponding families. `lczd()`, `local_retention()`, `zeta_diversity()` and `zeta_species()` incorporate the options from the superseded entry points.
* Rewrites the six introductory chapters as an ecological handbook and compares prediction across zeta orders on matched site partitions.

* Adds simple workflows for zeta diversity, species contributions, composition partitioning, LCZD, local retention and environmental modelling.
* Fits, cross-validates and computes predictor importance with the validated model engines and site-group samplers. Species-informed sampling weights are applied automatically.
* Adds editable ggplot figures and six tutorials using the same openly licensed Amazonian stream-fish dataset. Mathematical foundations, sampling and model fitting have separate technical articles.

* Consolidates the frozen zetaGDUM implementation at commit `1ddbdb8` under the package name `multisite`.
* Documents exact incidence and abundance zeta, species contributions, relative-abundance dissimilarity, LCZD, local retention and additive MS-GDUM.
* Includes the matched spread-only comparator, coherent component prediction and held-out predictive attribution.
* Keeps exploratory likelihood, covariance, bootstrap and Bayesian inference out of the public interface. The API review records the disposition of all former exports.
* Rejects incompatible distances and invalid site indices before calling native matrix routines.
* Adds six tutorials, a methodological reference index, cross-platform checks and a GitHub Pages build.
