# Figure 6 finalisation: environmentally balanced combination sampling

Principal additive package. Support rules (>= 10 common profiles, >= 3 grid points, >= 0.20 log10 width, >= 2 spread bins, per-predictor and joint nearest-neighbour support) are **generated programmatically from `revision_fig6/01_support_machinery.R`** (`00_final6_common.R`) and are not relaxed. The balanced sampler is the one of the sampling-requirement simulation (commit e0b9380), unchanged.

| Step | Script | Output |
|---|---|---|
| Support comparison (random vs balanced; C = 4,000 / 6,000 / 16,000; 5 sampler seeds; both pools) | `10_support_compare.R` | `tables/support_compare_{orders,matched}.csv` |
| Pre-declared selection rule (written before any balanced contrast or prediction was computed) | `DECISION_RULE.md`, `60_final6_summary.R` | `tables/decision_candidates_shared_pool.csv` |
| All-site fits and matched contrasts for one configuration | `20_all_sites_tagged.R` (SAMPLER, CSIZE) | `tables/<sampler>_C<C>/fig6_*.csv` |
| 30 random 70/30 splits (training combinations from training sites only; evaluation on RANDOM combinations from held-out sites) | `30_splits_tagged.R`, `run_splits_chain.sh` | `tables/<tag>/fig6_splits_*.csv` |
| Split summaries | `50_tables_tagged.R` | `tables/<tag>/fig6_summary_*.csv` |
| Comparison across configurations | `60_final6_summary.R` | `tables/decision_*`, `heldout_skill_*`, `allsite_support_by_configuration.csv`, `attribution_ranking_stability_by_configuration.csv` |
| Figure | `../revision_final/80_figure6_final.R` | `../revision_final/figures/Figure6_final.*` (balanced C = 4,000), `FigureS6_random_combination_sensitivity.*` (random C = 6,000) |

`random_C6000` reproduces the earlier `revision_fig6` all-site tables exactly (checked); its split analysis here uses split-specific sampler seeds, so its split-level support counts differ from the earlier (single-seed) analysis; the earlier analysis remains in `revision_fig6`.
