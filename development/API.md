# Function names in multisite

The main entry points are `zeta_diversity()`, `zeta_species()`,
`zeta_partition()`, `lczd()`, `local_retention()`, `msgdum()`,
`msgdum_cv()`, `msgdum_importance()` and `msgdum_components()`.

## Migrating scripts

| Former name | Current name |
| --- | --- |
| `ugdm_*` | `msgdum_*` for the low-level design, fitting, prediction and diagnostic functions |
| `zeta_lczd(x, k, type = "relative")` | `lczd(x, order = k, type = "abundance")` |
| `zeta_local_retention(x, type = "occurrence", max_order = k)` | `local_retention(x, max_order = k, type = "incidence")` |
| `zeta_curve(x, kmax = k, type = "presence")` | `zeta_diversity(x, max_order = k, type = "incidence")` |
| `expected_species_contributions(x, k, type = "relative")` | `zeta_species(x, order = k, type = "abundance")` |
| `species_contributions()` | `zeta_species_sets()` |
| `conditional_zeta()`, `conditional_zeta_dissimilarity()` | `zeta_conditional()`, `zeta_conditional_dissimilarity()` |
| `dominance_matrix()`, `rarity_species_pool()` | `zeta_dominance_matrix()`, `zeta_rarity_pool()` |
| `pair_partition()` | `zeta_pair_partition()` |
| `set_weights()`, `site_weights()` | `sample_set_weights()`, `sample_site_weights()` |

Specify `max_order` when reproducing a decline curve because the introductory
interface defaults to ten orders or the number of sites, whichever is smaller.
`zeta_diversity(type = "dominance", p = 0.8)` retains the local-dominance
analysis. `lczd(type = "normalised", idx = groups, sampling_weights = weights)`
retains richness-normalised incidence for a supplied group sample.

## Advanced work

Use `msgdum_fit_position()` for explicit penalties, working weights or the
matched spread-only comparator. `msgdum_within_order_importance()` accepts
an evaluation design. `msgdum_validate()` retains the original fitter and
controls for response and group weighting, while `msgdum_cv()` validates a
fit from the high-level interface. The reference index groups tools for
finding and resolving inadequate environmental support.

The internal variance-based importance estimator has the name
`msgdum_variance_importance()`. The public `msgdum_importance()` uses
explained-deviance attribution. Internal estimators for exploratory
inference remain covered by the inherited tests.

Saved low-level fit and design objects retain their class identifiers.
The frozen-results check resolves the old and current names inside its
own environment. For the original analysis scripts and pinned software
version, see [manuscript reproduction](../manuscript-reproduction/README.md).
