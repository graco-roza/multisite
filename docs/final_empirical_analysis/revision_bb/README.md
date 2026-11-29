# revision_bb: GDUM-style inference (full-data fit + Bayesian bootstrap over sites)

Ports the pipeline of Hernández-Carrasco et al. 2026 (*Ecology Letters*, Sec. 2.3 option 2 and Fig. 5) to the principal additive MS-GDUM. No new estimator: same model, architectures, ridge, and the same 6,000 training combinations (seed 7000 + k) as `revision_fig6`; EPA shared lake pool.

* **Uncertainty.** d ~ Dirichlet(1,…,1) over sites, w_i = n·d_i; each combination is weighted by the product of its k site weights (k = 2 gives the paper's w_i·w_j). 200 replicates per cell plus one unweighted full-data fit (`rep = 0`). Macroinvertebrates orders 2,3,4,5,6,8,10,12; zooplankton orders 2,3,4,5.
* **Outputs (`tables/`).** `bb_curves.csv` (I-spline spread transformation f(x) and explicit position contribution g(x), median and 95%/50% bands, per component), `bb_coefficients.csv`, `bb_range_effects.csv`, `bb_importance_relative.csv` / `_absolute.csv` (Shapley across predictors; Owen spread vs position), `bb_ranking.csv`, `bb_ranking_pairwise.csv`, `bb_position_vs_spread.csv`, `bb_diagnostics.csv`.
* **Figures.** `FigureBB_spread_position_importance`, `FigureBB_S1_position_by_component`, `FigureBB_S2_importance_across_orders` (PDF + PNG).
* **Run.** From `final/` with `ZG_LIB6` = principal package: `NCORES=8 B=200 Rscript revision_bb/10_bb_run.R`, then `20_bb_tables.R`, `30_bb_figure.R`. `cells_v1/` holds the first run (term-level importance only), superseded.

## Caveats (reported, not fixed)
* Importance is **in-sample on the full data** (as in the paper), not held-out. Held-out skill comes from the earlier 30-split tables.
* Relative shares are undefined when explained deviance is not positive; such replicates are excluded and counted (`n_valid`), never imputed. Ranks use predictor-level Shapley (16 coalitions); relative shares at high orders rest on in-sample D2 of about 0.004-0.012, so absolute allocations are plotted across orders.
* Coalition refits can fail to converge. Full-data predictor-level importance failed for zooplankton order 3 (no point estimate; bootstrap values only); the term-level (spread vs position) split failed on the full data for macroinvertebrates order 2 and zooplankton order 3. Counts per cell: `bb_diagnostics.csv`. Failed replicates are not retried.
* Product weights shrink the effective number of combinations with order (median ESS about 1,500 at k = 2, 230 at k = 5, 20-60 at k = 8-12; minima near 1-3), so high-order bands are the least reliable.
* The TP, TN and Chl-a position terms are collinear (VIF about 4); position contributions are wide and partly offsetting. Spread coefficients are nonnegative by construction.
