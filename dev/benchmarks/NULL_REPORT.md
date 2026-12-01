# All pairs of dates against the two null models

Every run uses all pairs of dates in one model (the lag is a covariate) and, for Datasets 2, 3 and 4, all site pairs.
TREAM uses at most 150 site pairs per study and pair of dates (527k combinations; all site pairs would be far larger).
Nulls: **date permutation** (temporal order removed within sites; tests direction and persistence) and **stationary sampling** (each site redrawn from its own species frequencies; the floor set by sampling alone). 100 draws; model nulls 20 draws. Envelope = 2.5–97.5 % of draws.
Scripts: `common.R`, `dataset*/0*_all_pairs_null.R`, `06_null_synthesis.R`. Tables: `null_comparison_all.csv`, `null_comparison_model.csv`.

| Dataset | Gross change A vs permutation | A vs sampling floor | Net N | Lag slopes of N and C | Environmental model vs permutation |
|---|---|---|---|---|---|
| 2 Lakes (27 lakes, 5 decades, 3510 comb.) | below (persistence) | above | −0.013, inside permutation, below floor | N and C fall with lag, outside both nulls; A rises with lag | D²env, G_env above null |
| 3 Forests (3 surveys, 104k comb.) | inside | above | inside both | inside both | D²env and R²env inside; G_env at or below null |
| 4 Fish, small seines (56k comb.) | above | above | +0.041, above both | N rises, C falls with lag, outside both | D²env, R²env, G_env above null |
| 4 Fish, large seines (47k comb.) | below | inside | inside both | inside both | D²env and G_env above null |
| 7 TREAM (25 studies, 527k comb.) | below | above | −0.010, below both | N and C fall with lag, outside both | not run |
| 6 Rivers | not run: the Dataset 6 environment file was evicted by OneDrive and cannot be read | | | | |

What the nulls add:
- **Lakes, small-seine fish and TREAM carry directional temporal structure**: net change and compensation depend on the lag in a way that shuffling dates and resampling cannot reproduce. Lakes and TREAM move toward homogenisation with lag; small-seine fish toward differentiation.
- **Forests do not**: three surveys, change above the sampling floor but indistinguishable from random order, so no direction can be claimed there.
- **Persistence**: gross change sits below the permutation null in lakes, large seines and TREAM, i.e. communities change less between dates than random reordering would imply.
- **Environmental model**: lakes and fish explain more of the change than the permuted-date model (which keeps the same environment but breaks the link between its change and the community change); forests do not.
