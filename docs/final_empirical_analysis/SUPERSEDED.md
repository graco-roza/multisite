# Superseded figures, tables and scripts: do not include in the manuscript

| Item | Superseded by | Why |
|---|---|---|
| `figures/Figure5_main*`, `figures/Figure5_main_redesign*`, `FigureS5_full_pool_*`, `FigureS5_relative_importance_*`, `tables/fig5_*`, `20_fig5_fit.R`, `21_fig5_figure.R` | `revision_random/figures/Figure5_random_validation_matched` (principal), `revision_final5/figures/FigureS5_spatial_block_matched` (spatial supplement) | Spatial-block validation with an unpenalised NNLS spread-only comparator and the experimental interaction package |
| `revision_random/figures/Figure5_random_validation.*`, `FigureS5_random_validation_full_pool.*`, `FigureS5_random_panelA_splits_*`, `FigureS5_spatial_block_validation.*`, `rv5_*` tables, `71_fit_random.R`, `72_tables_random.R`, `73_fig5_random_figure.R` | the `*_matched` versions | NNLS comparator (unmatched penalties; produced spurious negative position gains at orders >= 8) |
| `fig5_revision/` (50-53, `figure5_*`) | `revision_final5`, `revision_random` | f7e115f scripts with the interaction wrappers; only the all-site conditional curves (panels C-D) are still used (identical to the principal package) |
| `figures/Figure6_main*`, `FigureS6_*` (components_R1-R6, full_pool, order5), `fig6_interaction/`, `fig6_shared/`, `fig6_full/`, `figure6_*.R`, `30_setup_fig6.R` | `revision_final/figures/Figure6_final` | Interaction-model Figure 6 (explicit spread x position terms withdrawn) |
| `revision_ident/`, `revision_sim/`, `figures/FigureS6_components_R6_added_value_position_interaction.*` | none (experimental branch only) | Interaction identifiability/recovery work; belongs to `experimental/interactions` |
| `revision_fig6/figures/Figure6_versionA_*`, `Figure6_versionB_*` | `revision_final/figures/Figure6_final`, `FigureS6_random_combination_sensitivity` | Random 6,000-combination version; kept as a sensitivity analysis only (its numbers use different matched windows) |
| `tables/model_settings.csv` (Figures 5-6 rows), `lib_ugdm.R` | `revision_final/tables/model_settings_final.csv`, `lib_principal.R` | Describe/call the withdrawn interaction functions |
| `figures/Figure3_main_redesign*`, `Figure4_main_redesign*` | `figures/Figure3_main`, `figures/Figure4_main` | Earlier designs (probably); **please confirm** |

The package branch `experimental/interactions` (f7e115f) retains the interaction implementation; nothing in the final analyses depends on it.
