# multisite 0.1.0

* Consolidates the frozen zetaGDUM implementation at commit `1ddbdb8` under the package name `multisite`.
* Documents exact incidence and abundance zeta, species contributions, relative-abundance dissimilarity, LCZD, local retention and additive MS-GDUM.
* Includes the matched spread-only comparator, coherent component prediction and held-out predictive attribution.
* Keeps exploratory likelihood, covariance, bootstrap and Bayesian inference out of the public interface. The API review records the disposition of all former exports.
* Rejects incompatible distances and invalid site indices before calling native matrix routines.
* Adds six tutorials, a methodological reference index, cross-platform checks and a GitHub Pages build.
