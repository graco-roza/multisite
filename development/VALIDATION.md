# Consolidation validation and limitations

## Scope and evidence

The final analysis handover fixes `principal/additive-msgdum` at
`1ddbdb875cff0be6d1743857cca20927e874de65` as the analysis implementation.
The consolidated package keeps its additive estimators, arithmetic and accepted
function signatures. It separates the supported interface from private research
code and rejects malformed native inputs. The [interface review](API.md)
accounts for every former export. Interactions and spatiotemporal methods
remain on their existing development branches. The final empirical analysis
remains in its separate [reproduction archive](../manuscript-reproduction/README.md).

- **Package checks.** macOS arm64, R 4.6.1. Full `R CMD check` passed including
  examples, six vignette rebuilds, the PDF manual and the test suite. The
  user-level R profile forced the obsolete C++14 request. Running the check
  with a clean startup profile removed that note without production compiler
  flags or a local profile change.
- **Tests.** The installed-package suite passed 1,711 assertions with zero
  failures, warnings or skips. The original, separately run gdmmTMB
  comparison passed one more assertion. It remains optional because it needs
  a GitHub-only dependency. The ordinary package test suite is self-contained.
  Its experimental empirical-likelihood smoke test checks the shared fitted
  target, weight accounting and chain diagnostics. The original finite-draw
  moment and effective-sample-size thresholds remain available with
  `MULTISITE_CHECK_EXPERIMENTAL=true`. These calibration assertions failed on
  Linux with short Monte Carlo budgets and are exploratory checks for a
  private procedure. The estimator code is unchanged.
- **Synthetic baseline.** Fourteen comparisons against a separate install of
  the frozen package agreed to a tolerance of `1e-10`. The shipped regression
  fixture uses `1e-7` to allow for platform-level numerical variation in the
  constrained fits. It exercises incidence and abundance curves, species
  contributions, LCZD, local retention, order information, relative-abundance
  components, predictions and within-order attribution.
- **Manuscript subset.** The original fixed 260-lake regression subset and
  fitting settings gave identical R objects in all 17 comparisons. These
  cover the original fit, linear and nonlinear position fits and diagnostics,
  held-out penalty selection, coherent and independent component fits,
  component predictions, attribution and site-level validation. Full
  manuscript analyses and simulations were left in the reproduction archive.

The check used Rcpp 1.1.2, nnls 1.6 and splines2 0.5.4. The round-trip
synthetic comparison can be reproduced with
`Rscript development/check-frozen-results.R <baseline-library> <multisite-library>`.
The manuscript comparison reused the fixed settings in the
[archived regression driver](https://github.com/graco-roza/multisite/blob/181b48b/docs/final_empirical_analysis/revision_pkg/regress_additive_equivalence.R)
with an explicit input path and the two installed package names.

## Known limitations

- The finite community estimand depends on site definitions, detection,
  taxonomic consistency and the suitability of within-site proportions.
  Relative-abundance calculations require a positive row total. Raw-count
  decompositions are sensitive to variation in sampling effort.
- Exact conditional pair output and geographic distance matrices have
  quadratic storage costs. Large orders can have many combinations and little
  sharing. A large combination budget cannot substitute for more observed
  sites. Numerical integration errors measure repeated draws from the fixed
  site pool.
- The model is additive and uses working fractional-binomial loss.
  Reused sites induce dependence. Held-out scores and Shapley/Owen allocations
  are predictive descriptions. Correlation can distribute predictive
  information among covariates, and negative allocations can occur.
- Component support uses spread–position bins separately for each predictor.
  These bins can omit sparse cells and cannot guarantee joint multivariate
  support. A weakly supported higher-order contrast can be sensitive to
  the sampled site sets and the choice of held-out sites.
- The final ranking validation recorded coalition-fit failures in 18.9% of
  component fits and 0.5% of position fits under its simulation design.
  Failures can produce missing allocations. Near-tied or correlated
  predictors can have unstable rankings. Convergence, support and held-out
  skill should accompany substantive interpretation.
- Independent component regressions can produce a closure error. The
  coherent model enforces closure, while information for its heterogeneity
  share can be weak where total dissimilarity is low.
- The development repository preserves unpublished methods and optional
  cross-package checks. Recreating the complete manuscript additionally
  requires the original datasets and local-path changes documented in the
  final handover.
- The source tarball uses the current repository name in GitHub and the
  configured Pages URL. A release tag, archive DOI and submission status
  belong to the eventual authorised release.
